"""Build a protein-change index of pathogenic ClinVar missense variants (for PS1 and PM5).

Input: ClinVar's variant_summary.txt.gz. Each row's Name looks like
    NM_005228.5(EGFR):c.2573T>G (p.Leu858Arg)
from which we take the gene and protein change.
"""

from __future__ import annotations

import csv
import gzip
import re
from pathlib import Path

NAME_RE = re.compile(r"^\S+?\((?P<gene>[^)]+)\):c\.\S+ \((?P<protein>p\.[^)]+)\)")
MISSENSE_RE = re.compile(r"^p\.(?P<ref>[A-Z][a-z]{2})(?P<pos>\d+)(?P<alt>[A-Z][a-z]{2})$")
PATHOGENIC_RE = re.compile(r"^(Pathogenic|Likely pathogenic|Pathogenic/Likely pathogenic)(;|$)")

OUTPUT_COLUMNS = ["gene", "ref_aa", "aa_pos", "alt_aa", "chrom", "pos", "ref", "alt",
                  "significance", "stars", "variation_id"]


def review_stars(status: str) -> int:
    """ClinVar review status -> gold stars (0-4). Works for both the VCF (underscore) and TSV forms."""
    s = status.replace("_", " ").replace("&", " ").lower()
    if "no assertion" in s or "no classification" in s:   # contains "criteria provided" too, so check first
        return 0
    if "practice guideline" in s:
        return 4
    if "expert panel" in s:
        return 3
    if "multiple submitters" in s and "no conflicts" in s:
        return 2
    if "criteria provided" in s:      # single submitter, or conflicting classifications
        return 1
    return 0


def parse_missense(protein: str) -> tuple[str, int, str] | None:
    """'p.Leu858Arg' -> ('Leu', 858, 'Arg'); None for anything that is not a simple missense change."""
    m = MISSENSE_RE.match(protein)
    if not m or m["ref"] == m["alt"] or m["alt"] == "Ter":
        return None
    return m["ref"], int(m["pos"]), m["alt"]


# ---------------------------------------------------------------- truncating (LoF) variants, for PVS1

LOF_NAME_RE = re.compile(r"^\S+?\((?P<gene>[^)]+)\):(?P<cdna>c\.\S+)(?: \((?P<protein>p\.[^)]+)\))?")
CANONICAL_SPLICE_RE = re.compile(r"^c\.[-*]?\d+[+-][12](?!\d)")
LOF_OUTPUT_COLUMNS = ["gene", "chrom", "pos", "ref", "alt", "kind", "significance", "stars", "variation_id"]


def truncating_kind(cdna: str, protein: str | None) -> str | None:
    """Classify a ClinVar HGVS name as nonsense / frameshift / canonical splice, else None.

    'c.68_69del (p.Glu23fs)' -> frameshift; 'c.181T>G (p.Cys61Gly)' -> None;
    'c.5266dup (p.Gln1756fs)' -> frameshift; 'c.4185+1G>A' -> splice; 'c.1687C>T (p.Gln563Ter)' -> nonsense.
    """
    if protein:
        if protein.startswith("p.Ter") or protein.endswith("="):     # stop-loss, synonymous
            return None
        if "fs" in protein:
            return "frameshift"
        if protein.endswith("Ter") or protein.endswith("*"):
            return "nonsense"
    if CANONICAL_SPLICE_RE.match(cdna):
        return "splice"
    return None


def build_lof_index(variant_summary: str | Path, output: str | Path, min_stars: int = 1) -> int:
    """Pathogenic / likely pathogenic truncating variants per gene (all variant types), as a gzipped TSV.

    Used by PVS1 as evidence that loss of function is a known disease mechanism for the gene."""
    seen: set[tuple] = set()
    n = 0
    with gzip.open(variant_summary, "rt", newline="") as fin, gzip.open(output, "wt", newline="") as fout:
        reader = csv.DictReader(fin, delimiter="\t")
        cols = reader.fieldnames or []
        sig_col = next(c for c in ("ClinicalSignificance", "GermlineClassification") if c in cols)
        writer = csv.writer(fout, delimiter="\t")
        writer.writerow(LOF_OUTPUT_COLUMNS)
        for row in reader:
            if row["Assembly"] != "GRCh38" or not PATHOGENIC_RE.match(row[sig_col]):
                continue
            stars = review_stars(row["ReviewStatus"])
            if stars < min_stars:
                continue
            name = LOF_NAME_RE.match(row["Name"])
            if not name:
                continue
            kind = truncating_kind(name["cdna"], name["protein"])
            if not kind or row["PositionVCF"] in ("", "-1", "na"):
                continue
            chrom = row["Chromosome"]
            chrom = "chrM" if chrom == "MT" else f"chr{chrom}"
            key = (name["gene"], chrom, row["PositionVCF"], row["ReferenceAlleleVCF"], row["AlternateAlleleVCF"])
            if key in seen:
                continue
            seen.add(key)
            writer.writerow([*key, kind, row[sig_col], stars, row["VariationID"]])
            n += 1
    return n


# ---------------------------------------------------------------- benign missense variants, for PM1

BENIGN_RE = re.compile(r"^(Benign|Likely benign|Benign/Likely benign)(;|$)")
BENIGN_OUTPUT_COLUMNS = ["gene", "aa_pos", "chrom", "pos", "ref", "alt", "stars", "variation_id"]


def build_benign_missense_index(variant_summary: str | Path, output: str | Path, min_stars: int = 1) -> int:
    """Benign / likely benign missense variants by residue. PM1 is not applied in a window that contains any."""
    seen: set[tuple] = set()
    n = 0
    with gzip.open(variant_summary, "rt", newline="") as fin, gzip.open(output, "wt", newline="") as fout:
        reader = csv.DictReader(fin, delimiter="\t")
        cols = reader.fieldnames or []
        sig_col = next(c for c in ("ClinicalSignificance", "GermlineClassification") if c in cols)
        writer = csv.writer(fout, delimiter="\t")
        writer.writerow(BENIGN_OUTPUT_COLUMNS)
        for row in reader:
            if row["Assembly"] != "GRCh38" or row["Type"] != "single nucleotide variant":
                continue
            if not BENIGN_RE.match(row[sig_col]):
                continue
            stars = review_stars(row["ReviewStatus"])
            if stars < min_stars:
                continue
            name = NAME_RE.match(row["Name"])
            aa = parse_missense(name["protein"]) if name else None
            if not aa:
                continue
            chrom = row["Chromosome"]
            chrom = "chrM" if chrom == "MT" else f"chr{chrom}"
            key = (name["gene"], aa[1], chrom, row["PositionVCF"], row["ReferenceAlleleVCF"], row["AlternateAlleleVCF"])
            if key in seen:
                continue
            seen.add(key)
            writer.writerow([*key, stars, row["VariationID"]])
            n += 1
    return n


def build_index(variant_summary: str | Path, output: str | Path, min_stars: int = 1) -> int:
    """Write the index as a gzipped TSV and return the number of records."""
    seen: set[tuple] = set()
    n = 0
    with gzip.open(variant_summary, "rt", newline="") as fin, gzip.open(output, "wt", newline="") as fout:
        reader = csv.DictReader(fin, delimiter="\t")
        cols = reader.fieldnames or []
        # ClinVar renamed this column in 2024; support both names
        sig_col = next(c for c in ("ClinicalSignificance", "GermlineClassification") if c in cols)
        writer = csv.writer(fout, delimiter="\t")
        writer.writerow(OUTPUT_COLUMNS)
        for row in reader:
            if row["Assembly"] != "GRCh38" or row["Type"] != "single nucleotide variant":
                continue
            if not PATHOGENIC_RE.match(row[sig_col]):
                continue
            stars = review_stars(row["ReviewStatus"])
            if stars < min_stars:
                continue
            name = NAME_RE.match(row["Name"])
            if not name:
                continue
            aa = parse_missense(name["protein"])
            if not aa:
                continue
            chrom = row["Chromosome"]
            chrom = "chrM" if chrom == "MT" else f"chr{chrom}"
            key = (name["gene"], *aa, chrom, row["PositionVCF"], row["ReferenceAlleleVCF"], row["AlternateAlleleVCF"])
            if key in seen:
                continue
            seen.add(key)
            writer.writerow([name["gene"], aa[0], aa[1], aa[2], chrom, row["PositionVCF"],
                             row["ReferenceAlleleVCF"], row["AlternateAlleleVCF"],
                             row[sig_col], stars, row["VariationID"]])
            n += 1
    return n
