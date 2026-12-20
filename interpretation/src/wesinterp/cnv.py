"""Classification of exon-level CNV calls (ExomeDepth) with a subset of the ACMG/ClinGen CNV standards.

Riggs et al. 2020, Genet Med 22:245 (ACMG/ClinGen technical standards for constitutional CNVs) score a CNV in
sections; this module uses the ones that need only gene content and dosage curation:

  Section 2, the strongest single gene (not summed):
    copy-number loss
      2A   complete deletion of an established haploinsufficient gene (ClinGen HI score 3)    1.00
      2C-1 5' partial deletion of an HI gene that removes the first coding exon (start codon) 0.90
      2E   intragenic deletion of an HI gene, out of frame (PVS1)                            0.90
           intragenic in-frame: PVS1_Strong 0.45, or PVS1_Moderate 0.30 when < 10% of the protein
      2D-4 3' partial deletion (last exon and others)                                       0.45 (Riggs: up to 0.90)
      2D-3 last coding exon only                                                             0.30
      2H   predicted haploinsufficient gene (gnomAD LOEUF < 0.35), complete or LoF deletion  0.15
    copy-number gain
      2A   complete duplication of an established triplosensitive gene (ClinGen TS score 3)  1.00
      2I   intragenic duplication inside an HI gene: flagged (may disrupt the gene), not scored
  Section 3, number of protein-coding genes in the CNV:
      loss 25-34: 0.45, >= 35: 0.90      gain 35-49: 0.45, >= 50: 0.90

Pathogenic >= 0.99, likely pathogenic 0.90-0.98, otherwise uncertain significance. Sections 1 (non-coding CNVs) and
4-5 (population frequency, literature, segregation) are not scored: there is no CNV population database here, so a
common benign CNV is reported as uncertain, never as benign. Recessive genes are not dosage-scored; a homozygous
deletion of one, or a heterozygous deletion with a second variant in the same gene, is flagged for review.
"""

from __future__ import annotations

import csv
from collections import defaultdict
from dataclasses import dataclass, field

CORRELATION_MIN = 0.97          # ExomeDepth: below this the reference does not fit the sample (other kit, bad QC)
HOMOZYGOUS_RATIO = 0.15         # observed/expected reads below this: no copies left
LOEUF_HI = 0.35                 # 2H: predicted haploinsufficient
RECESSIVE = {"AR", "XLR"}


@dataclass(frozen=True)
class GeneModel:
    gene: str
    transcript: str
    n_exons: int
    cds_total: int


@dataclass
class CNVCall:
    chrom: str
    start: int
    end: int
    type: str                    # "deletion" | "duplication"
    nexons: int
    bf: float
    ratio: float
    reads_expected: float
    reads_observed: float
    exons: list[str]             # target names GENE|TX|exon|n_exons|cds_bp

    @property
    def key(self) -> str:
        return f"{self.chrom}:{self.start}-{self.end}:{'DEL' if self.type == 'deletion' else 'DUP'}"


@dataclass
class GeneHit:
    gene: str
    transcript: str
    exons: list[int]             # coding exon numbers 5'->3'
    n_exons: int
    region: str                  # complete | 5' end | 3' end | last exon | intragenic
    cds_bp: int                  # coding bp in the affected exons
    cds_total: int | None
    in_frame: bool | None        # for intragenic losses

    @property
    def exon_label(self) -> str:
        """Coding exons of the MANE Select transcript, numbered 5'->3'."""
        if self.region == "complete":
            return f"all {self.n_exons} coding exons"
        lo, hi = min(self.exons), max(self.exons)
        return f"coding exon {lo}" if lo == hi else f"coding exons {lo}-{hi}"


@dataclass
class CNVResult:
    call: CNVCall
    genes: list[GeneHit]
    evidence: list[tuple[str, float, str]]
    points: float
    classification: str
    copy_number: str
    flags: list[str] = field(default_factory=list)
    phenotype_score: float | None = None
    matched_genes: list[str] = field(default_factory=list)


def _int(x: str) -> int:
    return int(float(x))


def read_calls(path: str) -> list[CNVCall]:
    calls = []
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if float(row["BF"]) <= 0:      # no support for a CNV (exomedepth_call.R drops these too)
                continue
            calls.append(CNVCall(
                chrom=row["chrom"], start=_int(row["start"]), end=_int(row["end"]), type=row["type"],
                nexons=_int(row["nexons"]), bf=float(row["BF"]), ratio=float(row["reads_ratio"]),
                reads_expected=float(row["reads_expected"]), reads_observed=float(row["reads_observed"]),
                exons=[e for e in row["exons"].split(";") if e]))
    return calls


def read_qc(path: str) -> list[dict]:
    with open(path, newline="") as fh:
        return [dict(r) for r in csv.DictReader(fh, delimiter="\t")]


def qc_status(qc: list[dict]) -> tuple[bool, str]:
    """(passed, message). Every region called (autosomes, chrX) must reach CORRELATION_MIN."""
    if not qc:
        return False, "no CNV QC metrics"
    bad = [r for r in qc if float(r["correlation"]) < CORRELATION_MIN]
    text = "; ".join(f"{r['region']} r={float(r['correlation']):.4f} with {r['n_references']} reference(s)"
                     for r in qc)
    if bad:
        return False, (f"reference correlation below {CORRELATION_MIN} ({text}): the sample does not match the "
                       "reference panel (different capture kit or poor library), so CNV calls are not reported")
    return True, text


def load_gene_models(path: str) -> dict[str, GeneModel]:
    """Gene models from the CNV target BED (or a counts TSV with a `name` column)."""
    exons: dict[str, dict[int, int]] = defaultdict(dict)
    info: dict[str, tuple[str, int]] = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 4 or f[0] == "chrom":
                continue
            name = f[3]
            parts = name.split("|")
            if len(parts) != 5:
                continue
            gene, tx, num, n, bp = parts
            exons[gene][int(num)] = int(bp)
            info[gene] = (tx, int(n))
    return {g: GeneModel(g, info[g][0], info[g][1], sum(e.values())) for g, e in exons.items()}


def gene_hits(call: CNVCall, models: dict[str, GeneModel] | None = None) -> list[GeneHit]:
    by_gene: dict[str, dict[int, int]] = defaultdict(dict)
    meta: dict[str, tuple[str, int]] = {}
    for name in call.exons:
        parts = name.split("|")
        if len(parts) != 5:
            continue
        gene, tx, num, n, bp = parts
        by_gene[gene][int(num)] = int(bp)
        meta[gene] = (tx, int(n))
    hits = []
    for gene, ex in by_gene.items():
        tx, n = meta[gene]
        nums = sorted(ex)
        if len(nums) >= n:
            region = "complete"
        elif 1 in ex:
            region = "5' end"
        elif n in ex:
            region = "last exon" if nums == [n] else "3' end"
        else:
            region = "intragenic"
        bp = sum(ex.values())
        model = (models or {}).get(gene)
        hits.append(GeneHit(gene, tx, nums, n, region, bp, model.cds_total if model else None,
                            (bp % 3 == 0) if region == "intragenic" else None))
    hits.sort(key=lambda h: h.gene)
    return hits


def _loss_points(h: GeneHit, hi: str, loeuf: float | None) -> tuple[str, float, str] | None:
    if hi == "3":
        if h.region == "complete":
            return "2A", 1.0, f"complete deletion of {h.gene}, an established haploinsufficient gene (ClinGen HI 3)"
        if h.region == "5' end":
            return ("2C-1", 0.90, f"deletes the 5' end of {h.gene} ({h.exon_label}, including the start codon); "
                                  "ClinGen HI 3")
        if h.region == "intragenic":
            if not h.in_frame:
                return "2E", 0.90, f"intragenic out-of-frame deletion of {h.gene} ({h.exon_label}): PVS1; ClinGen HI 3"
            frac = h.cds_bp / h.cds_total if h.cds_total else None
            if frac is not None and frac < 0.10:
                return ("2E", 0.30, f"in-frame deletion of {h.gene} ({h.exon_label}, {frac:.0%} of the coding "
                                    "sequence): PVS1_Moderate; ClinGen HI 3")
            pct = f", {frac:.0%} of the coding sequence" if frac is not None else ""
            return "2E", 0.45, f"in-frame deletion of {h.gene} ({h.exon_label}{pct}): PVS1_Strong; ClinGen HI 3"
        if h.region == "3' end":
            return ("2D-4", 0.45, f"deletes the 3' end of {h.gene} ({h.exon_label}); ClinGen HI 3 "
                                  "(scored conservatively)")
        if h.region == "last exon":
            return "2D-3", 0.30, f"deletes only the last coding exon of {h.gene}; ClinGen HI 3"
    lof_like = h.region in ("complete", "5' end") or (h.region == "intragenic" and h.in_frame is False)
    if loeuf is not None and loeuf < LOEUF_HI and lof_like:
        return "2H", 0.15, f"{h.gene} is predicted haploinsufficient (gnomAD LOEUF {loeuf:.2f} < {LOEUF_HI})"
    return None


def _gain_points(h: GeneHit, ts: str) -> tuple[str, float, str] | None:
    if ts == "3" and h.region == "complete":
        return "2A", 1.0, f"complete duplication of {h.gene}, an established triplosensitive gene (ClinGen TS 3)"
    return None


def _gene_count_points(cnv_type: str, n: int) -> tuple[str, float, str] | None:
    if cnv_type == "deletion":
        if n >= 35:
            return "3C", 0.90, f"{n} protein-coding genes deleted (>= 35)"
        if n >= 25:
            return "3B", 0.45, f"{n} protein-coding genes deleted (25-34)"
    else:
        if n >= 50:
            return "3C", 0.90, f"{n} protein-coding genes duplicated (>= 50)"
        if n >= 35:
            return "3B", 0.45, f"{n} protein-coding genes duplicated (35-49)"
    return None


def classify_points(points: float) -> str:
    if points >= 0.99:
        return "Pathogenic"
    if points >= 0.90:
        return "Likely pathogenic"
    return "Uncertain significance"


def copy_number(call: CNVCall, sex: str = "") -> str:
    """Copy number estimate from the observed/expected read ratio (chrX in males: one expected copy)."""
    base = 1 if call.chrom == "chrX" and sex.lower() == "male" else 2
    cn = round(call.ratio * base)
    if call.type == "deletion":
        # 0 copies only below the same ratio that flags a homozygous deletion, so the two never disagree
        cn = 0 if base == 1 or call.ratio < HOMOZYGOUS_RATIO else 1
    else:
        cn = max(cn, base + 1)
    return f"{max(cn, 0)} (expected {base})"


def classify_cnv(call: CNVCall, *, hi: dict[str, str], ts: dict[str, str], loeuf: dict[str, float],
                 gene_modes: dict[str, set[str]] | None = None, models: dict[str, GeneModel] | None = None,
                 sex: str = "") -> CNVResult:
    hits = gene_hits(call, models)
    gene_modes = gene_modes or {}
    section2 = []
    flags = []
    for h in hits:
        if call.type == "deletion":
            e = _loss_points(h, hi.get(h.gene, ""), loeuf.get(h.gene))
        else:
            e = _gain_points(h, ts.get(h.gene, ""))
            if hi.get(h.gene) == "3" and h.region == "intragenic":
                flags.append(f"intragenic duplication inside {h.gene} (ClinGen HI 3) may disrupt the gene if in "
                             "tandem (Riggs 2I): not scored")
        if e:
            section2.append(e)
    evidence = []
    if section2:
        evidence.append(max(section2, key=lambda e: e[1]))
    g = _gene_count_points(call.type, len(hits))
    if g:
        evidence.append(g)
    points = round(sum(e[1] for e in evidence), 2)

    homozygous = call.type == "deletion" and call.ratio < HOMOZYGOUS_RATIO
    male_x = call.chrom == "chrX" and sex.lower() == "male"
    for h in hits:
        modes = gene_modes.get(h.gene, set())
        # purely recessive (as for PM2): genes with dominant disease too are covered by the dosage scoring
        recessive = (bool(modes) and modes <= RECESSIVE) or hi.get(h.gene) == "30"
        if call.type != "deletion" or not recessive:
            continue
        if homozygous:
            what = "hemizygous" if male_x else "homozygous"
            flags.append(f"{what} deletion of {h.gene} ({h.exon_label}), a recessive disease gene: biallelic loss")
        else:
            flags.append(f"heterozygous deletion of {h.gene}, a recessive disease gene: look for a second variant")
    if call.nexons == 1:
        flags.append("single-exon call: lower confidence, confirm by an orthogonal method (MLPA, qPCR)")
    return CNVResult(call, hits, evidence, points, classify_points(points), copy_number(call, sex), flags)


def link_snvs(results: list[CNVResult], snv_results) -> None:
    """Flag heterozygous deletions with a non-benign small variant in the same gene (possible compound
    heterozygote: the small variant may be in trans, or hemizygous if it lies inside the deletion)."""
    by_gene = defaultdict(list)
    for r in snv_results:
        if r.classification in ("Pathogenic", "Likely pathogenic", "Uncertain significance"):
            by_gene[r.variant.gene].append(r)
    for res in results:
        if res.call.type != "deletion":
            continue
        for h in res.genes:
            for r in by_gene.get(h.gene, []):
                v = r.variant
                inside = res.call.chrom == v.chrom and res.call.start <= v.pos <= res.call.end
                where = "inside the deletion (apparent homozygote: hemizygous)" if inside else "elsewhere in the gene"
                res.flags.append(f"{h.gene} also carries {v.hgvsp or v.hgvsc or v.key} ({r.classification}, "
                                 f"{v.genotype}) {where}")


def add_phenotypes(results: list[CNVResult], patient_terms, annotations, ontology) -> None:
    """Best phenotype match among the genes of each CNV (for ranking, not classification)."""
    from .hpo import phenotype_score
    if not patient_terms:
        return
    for res in results:
        best, genes = 0.0, []
        for h in res.genes:
            score, _ = phenotype_score(patient_terms, h.gene, annotations, ontology)
            if score > best + 1e-9:
                best, genes = score, [h.gene]
            elif abs(score - best) <= 1e-9 and score > 0:
                genes.append(h.gene)
        res.phenotype_score, res.matched_genes = round(best, 4), genes


CLASS_ORDER = {"Pathogenic": 0, "Likely pathogenic": 1, "Uncertain significance": 2}


def sort_results(results: list[CNVResult]) -> list[CNVResult]:
    return sorted(results, key=lambda r: (CLASS_ORDER[r.classification], -bool(r.flags and any(
        "biallelic" in f or "also carries" in f for f in r.flags)), -(r.phenotype_score or 0), -r.call.bf))


def to_dict(r: CNVResult) -> dict:
    c = r.call
    return {
        "key": c.key, "chrom": c.chrom, "start": c.start, "end": c.end, "type": c.type, "nexons": c.nexons,
        "size_bp": c.end - c.start + 1, "bf": c.bf, "ratio": c.ratio, "copy_number": r.copy_number,
        "genes": [{"gene": h.gene, "transcript": h.transcript, "region": h.region, "exons": h.exon_label,
                   "n_exons": h.n_exons, "cds_bp": h.cds_bp, "in_frame": h.in_frame} for h in r.genes],
        "evidence": [{"code": code, "points": pts, "reason": why} for code, pts, why in r.evidence],
        "points": r.points, "classification": r.classification, "flags": r.flags,
        "phenotype_score": r.phenotype_score, "matched_genes": r.matched_genes,
    }
