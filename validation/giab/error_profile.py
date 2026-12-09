"""Break down hap.py errors: genotype errors (right site, wrong zygosity) vs allele errors vs pure misses.

Usage: python error_profile.py <benchmark dir>
"""

import csv
import sys
from pathlib import Path

bench = Path(sys.argv[1])
for name in ("cds", "cds_20x"):
    with open(bench / f"{name}.extended.csv") as fh:
        rows = [r for r in csv.DictReader(fh)
                if r["Subtype"] == "*" and r["Subset"] == "*" and r["Filter"] == "PASS" and r["Genotype"] == "*"]
    print(f"--- {name} ---")
    for r in rows:
        fp, fn = int(r["QUERY.FP"]), int(r["TRUTH.FN"])
        gt, al = int(float(r.get("FP.gt") or 0)), int(float(r.get("FP.al") or 0))
        print(f"{r['Type']:6s} FP={fp:5d} (genotype errors {gt}, allele errors {al}, novel sites {fp - gt - al})  "
              f"FN={fn:5d} (of which genotype errors {gt}, missed entirely {fn - gt})  "
              f"Ti/Tv truth {r.get('TRUTH.TOTAL.TiTv_ratio', '')} query {r.get('QUERY.TOTAL.TiTv_ratio', '')}")
