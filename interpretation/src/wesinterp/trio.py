"""Trio analysis: where each of the proband's variants came from, from a joint-genotyped trio VCF
(scripts/trio_genotype.sh), and the ACMG evidence that follows from it.

  inheritance   "de novo" | "paternal" | "maternal" | "both parents" | "Mendelian error" | "unknown"
  PM6           assumed de novo (parentage not confirmed; ClinGen SVI), Moderate, only when the gene fits the
                patient's phenotype: an unaffected or unphenotyped proband's de novo variant is not evidence.
  PM3           recessive gene, in trans with a pathogenic (Moderate) or likely pathogenic (Supporting) variant
                (ClinGen SVI PM3 points: 1.0 and 0.5).

A de novo call needs both parents confidently homozygous reference (GQ >= 20, >= 10 reads, at most 1 alt read) and
a confident heterozygous proband (GQ >= 20, >= 10 reads, allele balance 0.2-0.8). Anything less is "unknown":
a missed call in a parent is the commonest cause of false de novo variants.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass

from .acmg.classifier import Classification, points_to_class
from .models import Evidence

MIN_GQ = 20
MIN_DP = 10
MAX_PARENT_ALT_READS = 1
PROBAND_AB = (0.2, 0.8)
RECESSIVE = {"AR", "XLR"}
PHENOTYPE_FIT = 0.6         # same cut-off the report uses for "matches the phenotype"
DE_NOVO_MAX_AF = 0.001      # gnomAD popmax: a de novo call above this is an artifact
CLUSTER_BP = 20             # apparent de novo variants this close together: misaligned reads
PLP = {"Pathogenic", "Likely pathogenic"}


@dataclass
class Call:
    alt_copies: int | None      # 0/1/2; None = no call
    dp: int
    gq: int
    alt_reads: int

    @property
    def confident(self) -> bool:
        return self.alt_copies is not None and self.gq >= MIN_GQ and self.dp >= MIN_DP


@dataclass
class TrioSite:
    proband: Call
    father: Call
    mother: Call


def _call(gt, dp, gq, ad) -> Call:
    alleles = [a for a in gt[:-1] if a is not None and a >= 0]
    copies = None if not alleles else sum(1 for a in alleles if a > 0)
    alt_reads = int(ad[1]) if ad is not None and len(ad) > 1 and ad[1] >= 0 else 0
    return Call(copies, max(int(dp), 0), max(int(gq), 0), alt_reads)


def load_trio(path: str, proband: str, father: str, mother: str) -> dict[str, TrioSite]:
    """key (chrom-pos-ref-alt) -> genotypes of the three samples, for every record of the trio VCF."""
    from cyvcf2 import VCF

    vcf = VCF(path)
    idx = {s: i for i, s in enumerate(vcf.samples)}
    missing = [s for s in (proband, father, mother) if s not in idx]
    if missing:
        raise SystemExit(f"trio VCF {path} has no sample(s) {', '.join(missing)} (samples: {', '.join(vcf.samples)})")
    sites = {}
    for rec in vcf:
        dp = rec.format("DP")
        ad = rec.format("AD")
        gq = rec.gt_quals
        calls = []
        for s in (proband, father, mother):
            i = idx[s]
            calls.append(_call(rec.genotypes[i], dp[i][0] if dp is not None else 0, gq[i],
                               ad[i] if ad is not None else None))
        sites[f"{rec.CHROM}-{rec.POS}-{rec.REF}-{rec.ALT[0]}"] = TrioSite(*calls)
    return sites


def _male_x(chrom: str, sex: str) -> bool:
    return chrom in ("chrX", "X") and sex.lower() == "male"


def inheritance(site: TrioSite | None, chrom: str = "", sex: str = "") -> tuple[str, str]:
    """(label, note) for one proband variant."""
    if site is None:
        return "unknown", "not in the trio VCF"
    p, f, m = site.proband, site.father, site.mother
    if not p.confident or not p.alt_copies:
        return "unknown", "proband genotype not confident in the trio call"
    if not (f.confident and m.confident):
        return "unknown", "low coverage or no call in a parent"
    f_has, m_has = f.alt_copies > 0, m.alt_copies > 0
    if _male_x(chrom, sex):                          # a son's X comes from his mother (outside PAR)
        if m_has:
            return "maternal", ""
        if f_has:
            return "Mendelian error", "on a son's X chromosome but carried only by the father"
        return _de_novo(p, f, m)
    if p.alt_copies == 2:
        if f_has and m_has:
            return "both parents", ""
        return "Mendelian error", ("homozygous but carried by one parent only: possible deletion on the other "
                                   "allele or uniparental disomy" if (f_has or m_has) else
                                   "homozygous but absent in both parents")
    if f_has and m_has:
        return "both parents", ""
    if f_has:
        return "paternal", ""
    if m_has:
        return "maternal", ""
    return _de_novo(p, f, m)


def _de_novo(p: Call, f: Call, m: Call) -> tuple[str, str]:
    ab = p.alt_reads / p.dp if p.dp else 0
    if (max(f.alt_reads, m.alt_reads) <= MAX_PARENT_ALT_READS and PROBAND_AB[0] <= ab <= PROBAND_AB[1]):
        return "de novo", (f"absent in both parents (father {f.dp} reads, mother {m.dp} reads); "
                           "parentage not confirmed")
    return "unknown", "absent in both parents but the read evidence is borderline (possible missed parental call)"


def _filter_de_novo(results: list[Classification]) -> None:
    """Apparent de novo calls that are genotyping artifacts, not new mutations (in the GIAB trio, 29 of 43 raw calls
    were common in gnomAD): a variant common in the population cannot be a new mutation, and several "de novo"
    variants within a few bases of each other come from misaligned reads."""
    dn = [r.variant for r in results if r.variant.inheritance == "de novo"]
    for v in dn:
        if v.popmax_af is not None and v.popmax_af >= DE_NOVO_MAX_AF:
            v.inheritance, v.inheritance_note = "unknown", (f"absent in both parents but common in gnomAD "
                                                            f"({v.popmax_af:.2g}): likely a genotyping artifact")
    dn = [v for v in dn if v.inheritance == "de novo"]
    for v in dn:
        near = {w.key for w in dn if w.chrom == v.chrom and w.key != v.key and abs(w.pos - v.pos) <= CLUSTER_BP}
        if near:
            v.inheritance, v.inheritance_note = "unknown", ("absent in both parents, but in a cluster of apparent de "
                                                            "novo variants: likely misaligned reads")


def mendelian_qc(sites: dict[str, TrioSite]) -> dict:
    """Mendelian error rate over autosomal sites where all three genotypes are confident and the proband carries
    the variant: a standard check that the samples are a real trio and the calls are sound."""
    n = errors = 0
    for key, s in sites.items():
        if key.split("-")[0] in ("chrX", "chrY", "chrM", "X", "Y", "MT"):
            continue
        if not (s.proband.confident and s.father.confident and s.mother.confident) or not s.proband.alt_copies:
            continue
        n += 1
        label, _ = inheritance(s)
        errors += label in ("Mendelian error", "de novo")
    return {"sites": n, "mendelian_errors": errors, "mendelian_error_rate": round(errors / n, 5) if n else None}


def _reclassify(r: Classification, extra: Evidence) -> None:
    r.evidence.append(extra)
    r.points = sum(e.points for e in r.evidence)
    label = points_to_class(r.points, r.evidence)
    if r.classification_basis == "ACMG criteria":          # not an expert-panel classification reused from ClinVar
        r.classification = label
    r.engine_classification = label


def apply_trio(results: list[Classification], sites: dict[str, TrioSite], sex: str,
               gene_modes: dict[str, set[str]], phenotype_fits=None) -> Counter:
    """Set variant.inheritance and add PM6 / PM3. phenotype_fits(gene) -> bool (None: no phenotype given)."""
    for r in results:
        v = r.variant
        v.inheritance, v.inheritance_note = inheritance(sites.get(v.key), v.chrom, sex)
    _filter_de_novo(results)

    for r in results:
        v = r.variant
        if v.inheritance == "de novo" and phenotype_fits and phenotype_fits(v.gene):
            _reclassify(r, Evidence("PM6", "Moderate", f"assumed de novo: {v.inheritance_note}"))

    by_gene: dict[str, list[Classification]] = defaultdict(list)
    for r in results:
        if r.variant.inheritance in ("paternal", "maternal"):
            by_gene[r.variant.gene].append(r)
    for gene, rs in by_gene.items():
        if not (gene_modes.get(gene, set()) & RECESSIVE) or len(rs) < 2:
            continue
        before = {id(r): r.classification for r in rs}          # partners' classes before PM3 (no circularity)
        for r in rs:
            partners = [w for w in rs if w is not r and w.variant.inheritance != r.variant.inheritance
                        and before[id(w)] in PLP]
            if not partners or any(e.code == "PM3" for e in r.evidence):
                continue
            w = max(partners, key=lambda w: before[id(w)] == "Pathogenic")
            strength = "Moderate" if before[id(w)] == "Pathogenic" else "Supporting"
            _reclassify(r, Evidence("PM3", strength, f"in trans (one allele from each parent) with "
                                                     f"{w.variant.hgvsp or w.variant.hgvsc} ({before[id(w)]})"))
    # one count per variant site: a variant annotated on several overlapping genes is one record per gene
    return Counter(inh for _, inh in {(r.variant.key, r.variant.inheritance) for r in results})
