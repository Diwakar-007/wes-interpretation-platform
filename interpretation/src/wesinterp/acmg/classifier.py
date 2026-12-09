"""Combine ACMG evidence into a 5-tier classification using the Bayesian points system
(Tavtigian et al. 2020): Pathogenic >= 10, Likely pathogenic 6..9, VUS 0..5,
Likely benign -1..-6, Benign <= -7. BA1 is stand-alone benign.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from ..clinvar_index import review_stars
from ..config import BENIGN, CLASS_POINTS
from ..models import Evidence, Variant
from .criteria import ALL_RULES, Context


@dataclass
class Classification:
    variant: Variant
    evidence: list[Evidence] = field(default_factory=list)
    points: int = 0
    classification: str = "Uncertain significance"
    clinvar_concordance: str = ""     # "", "concordant", "discordant"
    # The automated (points-based) call. Equal to `classification` unless an expert classification was reused.
    engine_classification: str = ""
    classification_basis: str = "ACMG criteria"

    @property
    def criteria(self) -> str:
        return ";".join(e.label for e in self.evidence)


def points_to_class(points: int, evidence: list[Evidence]) -> str:
    if any(e.code == "BA1" for e in evidence):
        return BENIGN
    for minimum, label in CLASS_POINTS:
        if points >= minimum:
            return label
    return BENIGN


def _tier(label: str) -> str:
    """Collapse a classification (ours or ClinVar's) to P / VUS / B."""
    s = label.lower().replace("_", " ")
    if "conflicting" in s:
        return "conflicting"
    if "pathogenic" in s:
        return "P"
    if "benign" in s:
        return "B"
    if "uncertain" in s:
        return "VUS"
    return ""


def clinvar_concordance(variant: Variant, our_class: str) -> str:
    """Compare with ClinVar when ClinVar's entry is well reviewed (>= 2 stars).
    A 'discordant' result means the variant needs manual review."""
    if not variant.clinvar_sig or review_stars(variant.clinvar_review) < 2:
        return ""
    theirs = _tier(variant.clinvar_sig)
    if theirs in ("", "conflicting"):
        return ""
    return "concordant" if theirs == _tier(our_class) else "discordant"


_EXPERT_CLASSES = {
    "pathogenic": "Pathogenic", "likely pathogenic": "Likely pathogenic",
    "pathogenic/likely pathogenic": "Likely pathogenic",
    "benign": "Benign", "likely benign": "Likely benign", "benign/likely benign": "Likely benign",
}


def expert_classification(variant: Variant) -> tuple[str, str] | None:
    """(class, basis) when ClinVar holds an expert-panel or practice-guideline (3-4 star) P/LP or B/LB
    classification. Laboratories reuse these rather than re-deriving them: they include case-level and
    functional evidence (PS3, PM3, PP1) that annotation alone cannot supply, e.g. CFTR p.Phe508del."""
    # The ClinVar match is by position, so every overlapping gene record carries it. Only reuse it on
    # protein-coding records: an antisense lncRNA (CFTR-AS1) must not inherit CFTR's classification.
    if variant.biotype != "protein_coding":
        return None
    stars = review_stars(variant.clinvar_review) if variant.clinvar_sig else 0
    if stars < 3:
        return None
    first = variant.clinvar_sig.replace("_", " ").split("|")[0].split(",")[0].split(";")[0].strip().lower()
    label = _EXPERT_CLASSES.get(first)
    if not label:
        return None
    source = "practice guideline" if stars == 4 else "expert panel"
    return label, f"ClinVar {source} ({stars} stars)"


def classify_variant(variant: Variant, ctx: Context) -> Classification:
    evidence = [e for rule in ALL_RULES if (e := rule(variant, ctx)) is not None]
    points = sum(e.points for e in evidence)
    label = points_to_class(points, evidence)
    result = Classification(variant, evidence, points, label, clinvar_concordance(variant, label),
                            engine_classification=label)
    expert = expert_classification(variant)
    if expert:
        result.classification, result.classification_basis = expert
    return result
