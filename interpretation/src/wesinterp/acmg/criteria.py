"""ACMG/AMP criteria (Richards et al. 2015) with ClinGen SVI refinements.

Each rule is a function (variant, context) -> Evidence | None, so it can be unit-tested on its own.
Only criteria that can be assessed from annotation alone are automated; criteria that need
case data (PS2/PM6 de novo, PS4 case-control, PP1 segregation, PS3/BS3 functional) are
left for the analyst.
"""

from __future__ import annotations

import re
from collections.abc import Callable
from dataclasses import dataclass, field

from ..clinvar_index import parse_missense
from ..config import BA1_EXCEPTIONS, DEFAULT_THRESHOLDS, FUNCTIONAL_REPEAT_GENES, Thresholds
from ..models import Evidence, Variant
from ..resources import ClinVarProteinIndex
from .vcep import VCEP_MISSENSE_RULES, VCEP_RULES, GeneRule, MissenseRule

LOF_CONSEQUENCES = {"stop_gained", "frameshift_variant", "splice_acceptor_variant", "splice_donor_variant"}
INFRAME_CONSEQUENCES = {"inframe_insertion", "inframe_deletion", "stop_lost"}


@dataclass
class Context:
    """Resources shared by all rules."""

    loeuf: dict[str, float] = field(default_factory=dict)
    clinvar_protein: ClinVarProteinIndex = field(default_factory=dict)
    clinvar_lof: dict[str, set[str]] = field(default_factory=dict)    # gene -> P/LP truncating variant keys
    clingen_hi: dict[str, str] = field(default_factory=dict)          # gene -> ClinGen haploinsufficiency score
    gene_modes: dict[str, set[str]] = field(default_factory=dict)   # e.g. {"CFTR": {"AR"}}
    # gene -> residue -> keys of benign missense variants; None = not loaded, which disables PM1
    clinvar_benign_missense: dict[str, dict[int, set[str]]] | None = None
    thresholds: Thresholds = DEFAULT_THRESHOLDS
    vcep: dict[str, GeneRule] = field(default_factory=lambda: dict(VCEP_RULES))   # gene -> ClinGen VCEP rule
    # gene -> PM5/PP2 strengths a ClinGen VCEP allows
    vcep_missense: dict[str, MissenseRule] = field(default_factory=lambda: dict(VCEP_MISSENSE_RULES))
    _missense_keys: dict[str, tuple[frozenset[str], frozenset[str]]] = field(default_factory=dict, repr=False)

    def missense_keys(self, gene: str) -> tuple[frozenset[str], frozenset[str]]:
        """(P/LP, B/LB) ClinVar missense variant keys in `gene`, for PP2. Cached per gene."""
        if gene not in self._missense_keys:
            path = frozenset(r.genomic_key for recs in self.clinvar_protein.get(gene, {}).values() for r in recs)
            benign = frozenset(k for keys in (self.clinvar_benign_missense or {}).get(gene, {}).values() for k in keys)
            self._missense_keys[gene] = (path, benign)
        return self._missense_keys[gene]

    def bs1_threshold(self, gene: str) -> tuple[float, str]:
        """BS1 allele-frequency cut-off for a gene, based on its known inheritance modes."""
        modes = self.gene_modes.get(gene, set())
        t = self.thresholds
        if modes and modes <= {"AR", "XLR"}:
            return t.bs1_af_recessive, "recessive"
        if modes and modes <= {"AD", "XLD"}:
            return t.bs1_af_dominant, "dominant"
        return t.bs1_af, "mixed/unknown inheritance" if modes else "inheritance unknown"

    def pm2_threshold(self, gene: str) -> tuple[float, str]:
        """PM2 popmax cut-off: higher for purely recessive genes, whose pathogenic alleles have common healthy carriers.
        Genes with both dominant and recessive disorders use the dominant cut-off, as for BS1: giving them the
        recessive one kept 4 more expert-panel P/LP calls (GCK, HBB, LDLR missense) but lost 494 correct benign
        calls in validation."""
        modes = self.gene_modes.get(gene, set())
        if modes and modes <= {"AR", "XLR"}:
            return self.thresholds.pm2_af_recessive, "recessive"
        return self.thresholds.pm2_af, "dominant/mixed/unknown inheritance"

    def lof_mechanism(self, gene: str, exclude_key: str = "") -> str | None:
        """Why loss of function is considered a disease mechanism for `gene`, or None.
        `exclude_key` leaves the variant being classified out of the ClinVar count."""
        hi = self.clingen_hi.get(gene)
        if hi == "3":
            return "ClinGen haploinsufficiency: sufficient evidence"
        if hi == "30":
            return "ClinGen: autosomal recessive, loss of function"
        n = len(self.clinvar_lof.get(gene, set()) - {exclude_key})
        if n >= self.thresholds.lof_clinvar_min:
            return f"{n} pathogenic truncating variants in ClinVar"
        loeuf = self.loeuf.get(gene)
        if loeuf is not None and loeuf < self.thresholds.loeuf_max:
            return f"LoF-intolerant, LOEUF {loeuf:.2f}"
        return None


def _has(variant: Variant, consequences: set[str]) -> bool:
    return bool(set(variant.consequence) & consequences)


def _is_missense(variant: Variant) -> bool:
    return "missense_variant" in variant.consequence


def _is_last_exon(variant: Variant) -> bool:
    try:
        number, total = variant.exon.split("/")
        return int(number) == int(total)
    except ValueError:
        return False


_HGVS_POS = re.compile(r"c\.([-*]?\d+)([+-]\d+)?(?:_([-*]?\d+)([+-]\d+)?)?")


def _cdna_positions(hgvsc: str) -> list[tuple[str, int]] | None:
    """(base, intron offset) for the start and end of an HGVS c. description; None if unparsable.
    'ENST...:c.1097+6_1097+11del' -> [('1097', 6), ('1097', 11)]"""
    m = _HGVS_POS.match(hgvsc.split(":")[-1])
    if not m:
        return None
    pos = [(m.group(1), int(m.group(2) or 0))]
    if m.group(3):
        pos.append((m.group(3), int(m.group(4) or 0)))
    return pos


def _removes_start_codon(v: Variant) -> bool:
    """True if the exonic HGVS range overlaps c.1-c.3 (e.g. c.-7_1del), whatever VEP's consequence says."""
    pos = _cdna_positions(v.hgvsc)
    if not pos or any(off != 0 or base.startswith("*") for base, off in pos):
        return False
    start, end = int(pos[0][0]), int(pos[-1][0])
    return start <= 3 and end >= 1


def _splice_null_artifact(v: Variant) -> str | None:
    """Why a splice_donor/acceptor call is not a canonical +/-1,2 change (ClinGen PVS1), or None.

    VEP computes consequences at the left-aligned VCF position, but HGVS is 3'-shifted. An indel in a
    repeat next to the splice site can 'touch' +1/+2 in VCF form while its equivalent 3'-shifted form
    (the same resulting sequence) leaves the canonical dinucleotide intact.
    Splice sites of 5'UTR introns are deliberately NOT excluded: ClinVar validation showed expert-panel
    pathogenic examples (GJB2 c.-22-2A>C, BRCA2 c.-40+1G>A, TP53 c.-29+1G>T)."""
    pos = _cdna_positions(v.hgvsc)
    if not pos:
        return None
    offsets = [off for _, off in pos]
    # An entirely exonic HGVS is still usually null: VEP omits 'frameshift' when the left-aligned indel touches
    # the splice site (MLH1 c.210_213del, MSH2 c.1760del) and whole-exon deletions remove coding sequence.
    # Only a start-codon deletion is re-routed (to start loss, see pvs1).
    if all(o == 0 for o in offsets) and _removes_start_codon(v):
        return "the 3'-shifted (HGVS) change lies in the exon and removes the start codon"
    same_side = len({base for base, _ in pos}) == 1 and (all(o > 0 for o in offsets) or all(o < 0 for o in offsets))
    if same_side and min(abs(o) for o in offsets) >= 3:
        return "canonical +/-1,2 splice dinucleotide is intact in the 3'-shifted (HGVS) description"
    return None


def _utr_only_indel(v: Variant) -> bool:
    """An insertion/deletion whose HGVS range lies entirely in a UTR (c.-N or c.*N, intron offsets allowed),
    e.g. NPRL3 c.-67-2_-38del: it removes a UTR splice site together with UTR sequence, so no coding base
    is changed and whether the transcript is lost cannot be predicted from annotation."""
    if len(v.ref) == 1 and len(v.alt) == 1:
        return False
    pos = _cdna_positions(v.hgvsc)
    return bool(pos) and all(base[0] in "-*" for base, _ in pos)


def ba1_exception(v: Variant) -> bool:
    """On the ClinGen BA1 exception list (common but not benign)."""
    c = re.sub(r"(dup|del|ins)[ACGT]+$", r"\1", v.hgvsc.split(":")[-1])
    return (v.gene, c) in BA1_EXCEPTIONS


# ---------------------------------------------------------------- pathogenic

def pvs1(v: Variant, ctx: Context) -> Evidence | None:
    """Null variant in a gene where loss of function causes disease.

    Simplified ClinGen PVS1 decision tree (Abou Tayoun 2018):
      - LoF mechanism: ClinGen dosage curation, ClinVar truncating variants or LOEUF (Context.lof_mechanism)
      - stop/frameshift in the LAST exon escapes nonsense-mediated decay -> Moderate
      - start_lost -> Moderate (also when VEP adds frameshift to a deletion that removes the start codon)
      - splice-only calls whose 3'-shifted HGVS spares the canonical +/-1,2 dinucleotide -> not applied
      - splice-only indels confined to a UTR (no coding base changed) -> Moderate. Single-nucleotide changes
        at UTR splice sites keep full strength: ClinVar expert panels classify most of them pathogenic
        (GJB2 c.-22-2A>C, GAA c.-32-2A>G, BRCA2 c.-40+1G>A).
    """
    is_lof = _has(v, LOF_CONSEQUENCES)
    if not (is_lof or "start_lost" in v.consequence):
        return None
    start_loss = "start_lost" in v.consequence
    if is_lof and not _has(v, {"stop_gained", "frameshift_variant"}) and _splice_null_artifact(v):
        if not _removes_start_codon(v):
            return None
        start_loss = True               # e.g. c.-7_1del called splice_acceptor at its left-aligned position
    note = ctx.lof_mechanism(v.gene, exclude_key=v.key)
    if note is None:
        return None
    if start_loss:
        return Evidence("PVS1", "Moderate", f"start_lost; LoF is a disease mechanism ({note})")
    if _has(v, {"stop_gained", "frameshift_variant"}) and _is_last_exon(v):
        return Evidence("PVS1", "Moderate", f"truncating variant in last exon, likely escapes NMD ({note})")
    if not _has(v, {"stop_gained", "frameshift_variant"}) and _utr_only_indel(v):
        return Evidence("PVS1", "Moderate", f"indel at a UTR splice site, no coding change; effect on the "
                                            f"transcript uncertain ({note})")
    return Evidence("PVS1", "VeryStrong", f"{'/'.join(sorted(set(v.consequence) & LOF_CONSEQUENCES))}; "
                                          f"LoF is a disease mechanism ({note})")


def ps1_pm5(v: Variant, ctx: Context) -> Evidence | None:
    """PS1: same amino-acid change as a known pathogenic variant (different nucleotide change).
    PM5: different amino-acid change at a residue where another missense change is pathogenic. Strong when
    >= Thresholds.pm5_strong_min_changes different changes there are pathogenic, unless the gene's ClinGen VCEP
    does not allow PM5 at Strong. PS1 and PM5 are not applied together."""
    if not _is_missense(v):
        return None
    aa = parse_missense(v.hgvsp)
    if not aa:
        return None
    ref_aa, aa_pos, alt_aa = aa
    known = ctx.clinvar_protein.get(v.gene, {}).get(aa_pos, [])
    known = [r for r in known if r.ref_aa == ref_aa and r.genomic_key != v.key]
    same = [r for r in known if r.alt_aa == alt_aa]
    if same:
        r = max(same, key=lambda x: x.stars)
        return Evidence("PS1", "Strong", f"same change {r.protein_change} is {r.significance} in ClinVar "
                                         f"(VCV{r.variation_id}, {r.stars}*) via a different nucleotide change")
    other = [r for r in known if r.alt_aa != alt_aa]
    if not other:
        return None
    changes = sorted({r.protein_change for r in other})
    n_strong = ctx.thresholds.pm5_strong_min_changes
    rule = ctx.vcep_missense.get(v.gene)
    vcep_allows = rule is None or rule.pm5 is None or "Strong" in rule.pm5
    if n_strong and len(changes) >= n_strong and vcep_allows:
        return Evidence("PM5", "Strong", f"{len(changes)} different changes at the same residue are P/LP in ClinVar "
                                         f"({', '.join(changes[:5])}{', ...' if len(changes) > 5 else ''})")
    r = max(other, key=lambda x: x.stars)
    return Evidence("PM5", "Moderate", f"different change at same residue, {r.protein_change}, "
                                       f"is {r.significance} in ClinVar (VCV{r.variation_id}, {r.stars}*)")


def pp2(v: Variant, ctx: Context) -> Evidence | None:
    """Missense variant in a gene with a low rate of benign missense variation, where missense variants are a
    common disease mechanism (ACMG 2015). Measured in ClinVar with the variant itself left out
    (Thresholds.pp2_*). Genes with a ClinGen VCEP specification follow the panel: most mark PP2 not applicable."""
    t = ctx.thresholds
    if not t.pp2_min_pathogenic or ctx.clinvar_benign_missense is None or not _is_missense(v):
        return None
    rule = ctx.vcep_missense.get(v.gene)
    if rule is not None and rule.pp2 is not None and "Supporting" not in rule.pp2:
        return None
    path, benign = ctx.missense_keys(v.gene)
    n_p, n_b = len(path - {v.key}), len(benign - {v.key})
    if n_p < t.pp2_min_pathogenic or n_b > t.pp2_max_benign_fraction * (n_p + n_b):
        return None
    return Evidence("PP2", "Supporting", f"{v.gene}: {n_p} P/LP vs {n_b} B/LB missense variants in ClinVar "
                                         f"({100 * n_b / (n_p + n_b):.0f}% benign)")


def pm1(v: Variant, ctx: Context) -> Evidence | None:
    """Mutational hotspot: pathogenic missense variants cluster at nearby residues and none are benign.
    Derived from ClinVar (Thresholds.pm1_*). The variant's own residue is not counted (that is PS1/PM5)."""
    if ctx.clinvar_benign_missense is None or not _is_missense(v):
        return None
    aa = parse_missense(v.hgvsp)
    if not aa:
        return None
    pos, w = aa[1], ctx.thresholds.pm1_window
    gene_p = ctx.clinvar_protein.get(v.gene, {})
    residues = [q for q in range(pos - w, pos + w + 1)
                if q != pos and any(r.genomic_key != v.key for r in gene_p.get(q, []))]
    if len(residues) < ctx.thresholds.pm1_min_residues:
        return None
    gene_b = ctx.clinvar_benign_missense.get(v.gene, {})
    if any(gene_b.get(q, set()) - {v.key} for q in range(pos - w, pos + w + 1)):
        return None
    return Evidence("PM1", "Moderate", f"hotspot: pathogenic missense in ClinVar at {len(residues)} other residues "
                                       f"within +/-{w} aa ({', '.join(map(str, residues))}), no benign missense")


def pm2(v: Variant, ctx: Context) -> Evidence | None:
    """Absent or extremely rare in gnomAD. Supporting strength per ClinGen SVI (2020), with an inheritance-aware
    cut-off scaled to gnomAD v4 (see config.Thresholds.pm2_af)."""
    rule = ctx.vcep.get(v.gene)
    if rule and rule.pm2:
        return _pm2_vcep(v, rule)
    if v.popmax_af is None:
        return Evidence("PM2", "Supporting", "absent from gnomAD")
    cutoff, basis = ctx.pm2_threshold(v.gene)
    if v.popmax_af < cutoff:
        return Evidence("PM2", "Supporting", f"gnomAD popmax AF {v.popmax_af:.2e} < {cutoff:g} ({basis})")
    return None


def _pm2_vcep(v: Variant, rule: GeneRule) -> Evidence | None:
    """PM2 with a ClinGen VCEP's own cut-off, always at Supporting strength (ClinGen SVI 2020). A few
    specifications allow Moderate (LDLR, the mitochondrial-disease genes), but pair it with gene-specific limits on
    PP3 and PM1 that are not implemented here: Moderate PM2 with the generic REVEL calibration made 49
    expert-panel VUS in LDLR likely pathogenic in validation."""
    if v.popmax_af is None:
        return Evidence("PM2", "Supporting", f"absent from gnomAD ({rule.source})")
    if rule.pm2 == "absent":
        return None
    if rule.pm2 == "ac1":
        if v.gnomad_ac is not None and v.gnomad_ac <= 1:
            return Evidence("PM2", "Supporting", f"a single allele in gnomAD ({rule.source})")
        return None
    af = v.gnomad_af if rule.pm2_af == "total" else v.popmax_af
    cutoff = float(rule.pm2)
    if af is not None and af < cutoff:
        return Evidence("PM2", "Supporting", f"gnomAD {rule.pm2_af} AF {af:.2e} < {cutoff:g} ({rule.source})")
    return None


def _faf(v: Variant) -> float | None:
    """Popmax filtering AF, or the AF itself when the FAF was not estimated (variants not read from VEP)."""
    return v.popmax_faf if v.popmax_faf is not None else v.popmax_af


def _inframe_indel(v: Variant) -> bool:
    return _has(v, {"inframe_insertion", "inframe_deletion"}) and not _has(v, LOF_CONSEQUENCES)


def _in_nonfunctional_repeat(v: Variant) -> bool:
    """In-frame indel inside a tandem repeat, in a gene whose coding repeats are not a known disease mechanism."""
    return _inframe_indel(v) and bool(v.repeat) and v.gene not in FUNCTIONAL_REPEAT_GENES


def pm4(v: Variant, ctx: Context) -> Evidence | None:
    """Protein length change from an in-frame indel outside a tandem repeat, or a stop-loss."""
    if _has(v, LOF_CONSEQUENCES) or not _has(v, INFRAME_CONSEQUENCES):
        return None
    if _in_nonfunctional_repeat(v):
        return None                                   # BP3 territory
    kind = "/".join(sorted(set(v.consequence) & INFRAME_CONSEQUENCES))
    note = ""
    if _inframe_indel(v) and v.repeat:
        note = f", in {v.repeat}: coding repeat expansions cause disease in {v.gene}"
    elif _inframe_indel(v) and v.repeat == "":
        note = ", not in a tandem repeat"
    return Evidence("PM4", "Moderate", f"protein length change ({kind}{note})")


def bp3(v: Variant, ctx: Context) -> Evidence | None:
    """In-frame indel in a repetitive region without a known function (ACMG 2015). Repetitive = a perfect tandem
    repeat in the reference; known function = the gene's coding repeats cause disease when expanded
    (config.FUNCTIONAL_REPEAT_GENES)."""
    if not _in_nonfunctional_repeat(v):
        return None
    return Evidence("BP3", "Supporting", f"in-frame indel in a tandem repeat {v.repeat}")


SPLICE_BP4_CONSEQUENCES = {"intron_variant", "splice_region_variant"}
# Near-splice positions (donor +3..+6, acceptor polypyrimidine tract) where SpliceAI under-calls known pathogenic
# variants (e.g. GAA c.-32-13T>G, RPE65 c.11+5G>A in validation): a low score alone is not taken as BP4 there.
SPLICE_BP4_GUARDED = {"splice_donor_5th_base_variant", "splice_donor_region_variant",
                      "splice_polypyrimidine_tract_variant"}


def _missense_score(v: Variant, t) -> tuple[str, float, tuple, tuple] | None:
    """(name, score, PP3 cut-offs strong->supporting, BP4 cut-offs strong->supporting) of the configured predictor."""
    revel = ("REVEL", v.revel, (t.revel_pp3_strong, t.revel_pp3_moderate, t.revel_pp3_supporting),
             (t.revel_bp4_strong, t.revel_bp4_moderate, t.revel_bp4_supporting))
    am = ("AlphaMissense", v.am_score, (t.am_pp3_strong, t.am_pp3_moderate, t.am_pp3_supporting),
          (t.am_bp4_strong, t.am_bp4_moderate, t.am_bp4_supporting))
    order = {"revel": [revel], "alphamissense": [am], "revel_am": [revel, am]}[t.missense_predictor]
    return next((p for p in order if p[1] is not None), None)


def pp3_bp4(v: Variant, ctx: Context) -> Evidence | None:
    """Computational evidence: REVEL for missense (Pejaver et al. 2022) and SpliceAI for splicing
    (Walker et al. 2023). PP3 is applied once, at the strongest level either predictor supports.
      - missense: REVEL PP3 if met, else SpliceAI >= 0.2 -> PP3_Supporting. REVEL BP4 only when SpliceAI
        (if scored) also predicts no splicing impact (<= 0.1).
      - other non-null variants: SpliceAI >= 0.2 -> PP3_Supporting; <= 0.1 -> BP4_Supporting for intronic and
        non-canonical splice-region variants, except at near-splice positions (donor +3..+6, polypyrimidine
        tract) where SpliceAI misses known pathogenic variants (synonymous variants use BP7 instead; UTR
        variants can act through other mechanisms, so no BP4).
    """
    t, sp = ctx.thresholds, v.spliceai
    splice_pp3 = sp is not None and sp >= t.spliceai_pp3 and not _has(v, LOF_CONSEQUENCES)
    splice_note = f"SpliceAI {v.spliceai_note}" if v.spliceai_note else f"SpliceAI {sp}"
    pred = _missense_score(v, t) if _is_missense(v) else None
    if pred is not None:
        name, s, pp3, bp4 = pred
        for cut, strength in zip(pp3, ("Strong", "Moderate", "Supporting")):
            if s >= cut:
                return Evidence("PP3", strength, f"{name} {s:.3f} >= {cut}")
        if splice_pp3:
            return Evidence("PP3", "Supporting", f"{splice_note} >= {t.spliceai_pp3} ({name} {s:.3f})")
        if sp is not None and sp > t.spliceai_bp4:
            return None             # protein effect predicted benign, but a splice effect is not excluded
        for cut, strength in zip(bp4, ("Strong", "Moderate", "Supporting")):
            if s <= cut:
                extra = f"; SpliceAI {sp:.2f} <= {t.spliceai_bp4}" if sp is not None else ""
                return Evidence("BP4", strength, f"{name} {s:.3f} <= {cut}{extra}")
        return None
    if splice_pp3:
        return Evidence("PP3", "Supporting", f"{splice_note} >= {t.spliceai_pp3}")
    if (sp is not None and sp <= t.spliceai_bp4 and _has(v, SPLICE_BP4_CONSEQUENCES)
            and not _has(v, LOF_CONSEQUENCES | {"synonymous_variant", "missense_variant"} | INFRAME_CONSEQUENCES
                         | SPLICE_BP4_GUARDED)):
        return Evidence("BP4", "Supporting", f"SpliceAI {sp:.2f} <= {t.spliceai_bp4}: no splicing impact predicted")
    return None


# ---------------------------------------------------------------- benign

def ba1(v: Variant, ctx: Context) -> Evidence | None:
    """Allele frequency > 5% in a continental population: stand-alone benign. Genes with a ClinGen VCEP rule use
    its cut-off on the filtering allele frequency instead."""
    rule = ctx.vcep.get(v.gene)
    if rule and rule.ba1 is not None:
        faf = _faf(v)
        if faf is not None and faf >= rule.ba1 and not ba1_exception(v):
            return Evidence("BA1", "StandAlone", f"gnomAD popmax filtering AF {faf:.2e} >= {rule.ba1:g} ({rule.source})")
        return None
    if v.popmax_af is not None and v.popmax_af > ctx.thresholds.ba1_af and not ba1_exception(v):
        return Evidence("BA1", "StandAlone", f"gnomAD popmax AF {v.popmax_af:.3f} > {ctx.thresholds.ba1_af}")
    return None


def bs1(v: Variant, ctx: Context) -> Evidence | None:
    """Allele frequency greater than expected for the disorder (inheritance-aware; not applied with BA1)."""
    if ba1_exception(v):
        return None
    rule = ctx.vcep.get(v.gene)
    if rule and rule.bs1 is not None:
        faf = _faf(v)
        if faf is None or (rule.ba1 is not None and faf >= rule.ba1):
            return None
        if faf >= rule.bs1:
            return Evidence("BS1", "Strong", f"gnomAD popmax filtering AF {faf:.2e} >= {rule.bs1:g} ({rule.source})")
        if rule.bs1_supporting is not None and faf >= rule.bs1_supporting:
            return Evidence("BS1", "Supporting", f"gnomAD popmax filtering AF {faf:.2e} >= {rule.bs1_supporting:g} "
                                                 f"({rule.source})")
        return None
    cutoff, basis = ctx.bs1_threshold(v.gene)
    if v.popmax_af is not None and cutoff < v.popmax_af <= ctx.thresholds.ba1_af:
        return Evidence("BS1", "Strong", f"gnomAD popmax AF {v.popmax_af:.4f} > {cutoff} ({basis})")
    return None


def bp7(v: Variant, ctx: Context) -> Evidence | None:
    """Synonymous change with no predicted splicing impact. With SpliceAI: score <= 0.1 (also inside the splice
    region). Without it (common variants are not scored): only outside the splice region."""
    if "synonymous_variant" not in v.consequence:
        return None
    if v.spliceai is not None:
        if v.spliceai <= ctx.thresholds.spliceai_bp4:
            return Evidence("BP7", "Supporting", f"synonymous, SpliceAI {v.spliceai:.2f} <= {ctx.thresholds.spliceai_bp4}")
        return None
    if "splice_region_variant" not in v.consequence:
        return Evidence("BP7", "Supporting", "synonymous, outside splice region")
    return None


ALL_RULES: list[Callable[[Variant, Context], Evidence | None]] = [
    pvs1, ps1_pm5, pm1, pm2, pm4, pp2, pp3_bp4, ba1, bs1, bp3, bp7,
]
