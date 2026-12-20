"""Gene-specific population-frequency rules from ClinGen Variant Curation Expert Panels (VCEPs).

The table (vcep_frequency.tsv, next to this file) holds the BA1, BS1 and PM2 cut-offs of the released ClinGen
specifications, checked against the registry text by validation/vcep/check_table.py. For a gene in the table these
replace the generic, inheritance-based cut-offs. BA1 and BS1 are compared with the estimated popmax filtering
allele frequency, as most specifications ask, and PM2 with the allele frequency (popmax or overall, as specified).
Using the frequency rather than its lower bound for PM2, and the lower bound for BA1/BS1 everywhere, errs on the
side of fewer automated codes when a specification says otherwise.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

TABLE = Path(__file__).with_name("vcep_frequency.tsv")


@dataclass(frozen=True)
class GeneRule:
    gene: str
    spec: str                     # ClinGen CSpec ID, e.g. GN009
    version: str
    ba1: float | None
    bs1: float | None
    bs1_supporting: float | None
    pm2: str                      # "", "absent", "ac1" or a cut-off
    pm2_strength: str
    pm2_af: str                   # "popmax" or "total"

    @property
    def source(self) -> str:
        return f"ClinGen VCEP {self.spec} v{self.version}"


def _float(value: str) -> float | None:
    return float(value) if value else None


def load_rules(path: Path = TABLE) -> dict[str, GeneRule]:
    rules = {}
    with path.open() as f:
        for row in csv.DictReader((line for line in f if not line.startswith("#")), delimiter="\t"):
            r = {k: (v or "").strip() for k, v in row.items()}          # trailing empty columns may be missing
            rules[r["gene"]] = GeneRule(r["gene"], r["spec"], r["version"], _float(r["ba1"]), _float(r["bs1"]),
                                        _float(r["bs1_supporting"]), r["pm2"], r["pm2_strength"] or "Supporting",
                                        r["pm2_af"] or "popmax")
    return rules


VCEP_RULES = load_rules()


# ---------------------------------------------------------------- missense criteria (PM5, PP2)

MISSENSE_TABLE = Path(__file__).with_name("vcep_missense.tsv")


@dataclass(frozen=True)
class MissenseRule:
    """Strengths a VCEP allows for PM5 and PP2. None = the specification does not cover the criterion;
    an empty set = the panel marks it not applicable."""
    gene: str
    specs: str
    pm5: frozenset[str] | None
    pp2: frozenset[str] | None

    @property
    def source(self) -> str:
        return f"ClinGen VCEP {self.specs.replace(';', ', ')}"


def _strengths(cell: str) -> frozenset[str] | None:
    if not cell:
        return None
    return frozenset() if cell == "-" else frozenset(cell.split(","))


def load_missense_rules(path: Path = MISSENSE_TABLE) -> dict[str, MissenseRule]:
    rules = {}
    with path.open() as f:
        for row in csv.DictReader((line for line in f if not line.startswith("#")), delimiter="\t"):
            r = {k: (v or "").strip() for k, v in row.items()}
            rules[r["gene"]] = MissenseRule(r["gene"], r["specs"], _strengths(r["pm5"]), _strengths(r["pp2"]))
    return rules


VCEP_MISSENSE_RULES = load_missense_rules()
