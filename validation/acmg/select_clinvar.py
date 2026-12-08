"""Select ClinVar truth variants for ACMG validation.

Cohorts
  expert   : all variants reviewed by an expert panel (3 stars) or in a practice guideline (4 stars)
  two_star : random sample of 2-star variants (multiple submitters, no conflicts), up to N per class

Truth classes: P/LP, VUS, B/LB (variants with other or combined labels such as risk_factor are skipped).

Usage: python select_clinvar.py clinvar.chr.vcf.gz out_dir [--per-class 3000] [--seed 42]
Writes out_dir/truth.vcf (input for VEP) and out_dir/truth.tsv.
"""

from __future__ import annotations

import argparse
import gzip
import random
from collections import Counter, defaultdict
from pathlib import Path

TIERS = {
    "Pathogenic": "P/LP", "Likely_pathogenic": "P/LP", "Pathogenic/Likely_pathogenic": "P/LP",
    "Benign": "B/LB", "Likely_benign": "B/LB", "Benign/Likely_benign": "B/LB",
    "Uncertain_significance": "VUS",
}
EXPERT = {"reviewed_by_expert_panel": 3, "practice_guideline": 4}
TWO_STAR = "criteria_provided,_multiple_submitters,_no_conflicts"


def parse_info(info: str) -> dict[str, str]:
    out = {}
    for item in info.split(";"):
        k, _, v = item.partition("=")
        out[k] = v
    return out


def candidate(line: str):
    """Return (cohort, stars, tier, info) or None."""
    f = line.split("\t", 8)
    ref, alt = f[3], f[4]
    if alt in (".", "") or "<" in alt or "," in alt or not set(ref + alt) <= set("ACGT"):
        return None
    info = parse_info(f[7])
    tier = TIERS.get(info.get("CLNSIG", ""))
    if not tier:
        return None
    rev = info.get("CLNREVSTAT", "")
    if rev in EXPERT:
        return "expert", EXPERT[rev], tier, info
    if rev == TWO_STAR:
        return "two_star", 2, tier, info
    return None


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("clinvar_vcf")
    ap.add_argument("out_dir")
    ap.add_argument("--per-class", type=int, default=3000)
    ap.add_argument("--seed", type=int, default=42)
    a = ap.parse_args()
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    # pass 1: find the 2-star candidates per class, then sample
    two_star = defaultdict(list)
    with gzip.open(a.clinvar_vcf, "rt") as fh:
        for i, line in enumerate(fh):
            if line.startswith("#"):
                continue
            c = candidate(line)
            if c and c[0] == "two_star":
                two_star[c[2]].append(i)
    rng = random.Random(a.seed)
    keep_two = set()
    for tier, idx in two_star.items():
        keep_two.update(rng.sample(idx, min(a.per_class, len(idx))))

    # pass 2: write the selected records
    counts = Counter()
    with gzip.open(a.clinvar_vcf, "rt") as fh, open(out / "truth.vcf", "w") as vcf, \
            open(out / "truth.tsv", "w") as tsv:
        tsv.write("key\tcohort\tstars\ttruth\tclnsig\tgene\tclinvar_id\tmc\n")
        for i, line in enumerate(fh):
            if line.startswith("##"):
                if line.startswith(("##fileformat", "##contig", "##reference")):
                    vcf.write(line)
                continue
            if line.startswith("#"):
                vcf.write('##INFO=<ID=CVID,Number=1,Type=String,Description="ClinVar variation ID">\n')
                vcf.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
                continue
            c = candidate(line)
            if not c or (c[0] == "two_star" and i not in keep_two):
                continue
            cohort, stars, tier, info = c
            f = line.rstrip("\n").split("\t")
            # INFO is reduced to the ID: the classifier must not see ClinVar's answer through the input
            vcf.write("\t".join([f[0], f[1], f[2], f[3], f[4], ".", ".", f"CVID={f[2]}"]) + "\n")
            gene = info.get("GENEINFO", "").split("|")[0].split(":")[0]
            mc = "&".join(x.split("|")[-1] for x in info.get("MC", "").split(",") if x)
            tsv.write(f"{f[0]}-{f[1]}-{f[3]}-{f[4]}\t{cohort}\t{stars}\t{tier}\t{info['CLNSIG']}\t{gene}\t{f[2]}\t{mc}\n")
            counts[(cohort, tier)] += 1
    for (cohort, tier), n in sorted(counts.items()):
        print(f"{cohort:9s} {tier:5s} {n:7d}")


if __name__ == "__main__":
    main()
