"""Which ClinVar P/LP variants no longer get full PVS1 after the splice/start-loss refinement, and why.
Usage: python inspect_splicefix.py <validation dir>"""
import csv
import sys
from collections import Counter
from pathlib import Path

from wesinterp.acmg.criteria import _splice_null_artifact
from wesinterp.models import Variant

d = Path(sys.argv[1])
truth = {}
with open(d / "truth.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["cohort"] == "expert":
            truth[r["key"]] = r
reasons, examples = Counter(), {}
with open(d / "predictions.acmg.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        key = f"{r['chrom']}-{r['pos']}-{r['ref']}-{r['alt']}"
        t = truth.get(key)
        if not t or t["truth"] != "P/LP" or r["gene"] != t["gene"]:
            continue
        cons = set(r["consequence"].split("&")) if r["consequence"] else set()
        v = Variant(chrom=r["chrom"], pos=int(r["pos"]), ref=r["ref"], alt=r["alt"], genotype="0/1", gene=r["gene"],
                    consequence=sorted(cons), hgvsc=r["hgvsc"])
        why = None
        if cons & {"splice_donor_variant", "splice_acceptor_variant"} and not cons & {"stop_gained", "frameshift_variant"}:
            why = _splice_null_artifact(v)
        if not why and "start_lost" in cons and "frameshift_variant" in cons:
            why = "start_lost + frameshift now Moderate"
        if why and r["classification"] not in ("Pathogenic", "Likely pathogenic"):
            reasons[why] += 1
            examples.setdefault(why, []).append(f"{r['gene']} {r['hgvsc']} [{r['consequence']}] -> {r['classification']}")
for why, n in reasons.most_common():
    print(f"{n:4d}  {why}")
    for e in examples[why][:8]:
        print("        ", e)
