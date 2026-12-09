"""Summarise a result.acmg.json: top candidates and all P/LP calls. Usage: python inspect_case.py <result.acmg.json> [n]"""
import json
import sys
from collections import Counter

d = json.load(open(sys.argv[1]))
n = int(sys.argv[2]) if len(sys.argv) > 2 else 12
vs = {(f"{v['chrom']}-{v['pos']}-{v['ref']}-{v['alt']}", v["gene"]): v for v in d["variants"]}
print("records:", len(d["variants"]), dict(Counter(v["classification"] for v in d["variants"])))
print(f"\nTop {n} candidates:")
for i, c in enumerate(d.get("candidates", [])[:n], 1):
    desc = []
    for k in c["variants"]:
        v = vs.get((k, c["gene"]))
        if v:
            desc.append(f"{v.get('hgvsp') or v.get('hgvsc')} {v['classification']} [{' '.join(e['code'] for e in v['evidence'])}] "
                        f"GT={v['genotype']} AF={v.get('popmax_af')} ClinVar={v.get('clinvar_sig') or '-'}")
    print(f"{i:2d}. {c['gene']:8s} score={c['score']:.3f} pheno={c['phenotype_score']:.2f} fit={c['inheritance_fit']}")
    for x in desc:
        print("      ", x)
print("\nAll P/LP:")
for v in d["variants"]:
    if v["classification"] in ("Pathogenic", "Likely pathogenic"):
        print(f"  {v['gene']:8s} {v.get('hgvsp') or v.get('hgvsc')} {v['classification']} [{' '.join(e['code'] for e in v['evidence'])}] "
              f"GT={v['genotype']} AF={v.get('popmax_af')} ClinVar={v.get('clinvar_sig') or '-'}")
