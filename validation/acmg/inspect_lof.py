"""Why does PVS1 miss truncating P/LP variants? Per-gene breakdown with LOEUF."""
import csv
import sys
from collections import Counter

sys.path.insert(0, "")
from evaluate import consequence_group, load_predictions, pick  # noqa: E402

truth_path, pred_path, loeuf_path = sys.argv[1:4]
preds = load_predictions(pred_path)
loeuf = {}
with open(loeuf_path) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        try:
            v = float(r["lof.oe_ci.upper"])
        except (ValueError, KeyError):
            continue
        g = r["gene"]
        if r.get("mane_select") == "true" or g not in loeuf:
            loeuf[g] = v

genes, fired = Counter(), Counter()
for t in csv.DictReader(open(truth_path), delimiter="\t"):
    if t["cohort"] != "expert" or t["truth"] != "P/LP" or t["key"] not in preds:
        continue
    p = pick(preds[t["key"]], t["gene"])
    if consequence_group(p["consequence"]).startswith("LoF"):
        genes[p["gene"]] += 1
        fired[p["gene"]] += "PVS1" in p["criteria"]
print("gene      LoF_P/LP  PVS1_fired  LOEUF")
for g, n in genes.most_common(20):
    print(f"{g:9s} {n:8d} {fired[g]:11d}  {loeuf.get(g, 'NA')}")
print("total", sum(genes.values()), "genes", len(genes))
