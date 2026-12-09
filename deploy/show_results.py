"""Print the classified variants of a result.acmg.json read from stdin (used by test_bundle.sh)."""
import json
import sys

d = json.load(sys.stdin)
for v in d["variants"]:
    codes = " ".join(e["code"] for e in v.get("evidence", []))
    name = v.get("hgvsp") or v.get("hgvsc") or ""
    print(f"{v['gene']:8s} {name:42s} AF={v.get('popmax_af')!s:10s} {v['classification']:24s} {codes}")
print("top candidates:", [c["gene"] for c in d.get("candidates", [])[:3]])
