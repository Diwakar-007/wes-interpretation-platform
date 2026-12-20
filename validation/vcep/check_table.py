"""Check interpretation/src/wesinterp/acmg/vcep_frequency.tsv against the ClinGen CSpec registry.

Downloads every specification (cached in the given folder), then confirms for each table row that the
specification is released at that version, covers the gene, and that every cut-off in the row appears in the
approved text of the matching criterion (BA1, BS1, PM2). Exits non-zero on any mismatch.

usage: python validation/vcep/check_table.py ~/ngs-data/annotation/cspec
"""

from __future__ import annotations

import csv
import json
import math
import re
import sys
import time
import urllib.request
from pathlib import Path

API = "https://cspec.genome.network/cspec"
TABLE = Path(__file__).resolve().parents[2] / "interpretation/src/wesinterp/acmg/vcep_frequency.tsv"


def fetch(url: str):
    req = urllib.request.Request(url, headers={"User-Agent": "exomelens-vcep-check"})
    return json.load(urllib.request.urlopen(req, timeout=120))


def spec(cache: Path, sid: str) -> dict:
    p = cache / "docs" / f"{sid}.json"
    if not p.exists():
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps(fetch(f"{API}/SequenceVariantInterpretation/id/{sid}")))
        time.sleep(0.5)
    return json.loads(p.read_text())["data"]


def numbers(text: str) -> set[float]:
    """Every number in the text as a fraction: decimals, percentages and 'N x 10<sup>-k</sup>' forms."""
    t = text.replace("\\", "")
    found = set()
    for m in re.finditer(r"(\d+(?:\.\d+)?)\s*[x×]\s*10\s*(?:<sup>)?\s*[-−](\d+)", t):
        found.add(float(m.group(1)) * 10 ** -int(m.group(2)))
    for m in re.finditer(r"(?<![\w.])(\d+(?:\.\d+)?)(\s*%)?", t):
        value = float(m.group(1))
        found.add(value / 100 if m.group(2) else value)
    return found


def rule_text(data: dict, gene: str, code: str, strength: str | None = None) -> str:
    parts = []
    for cc in data.get("ld", {}).get("CriteriaCode", []):
        c = cc["entContent"]
        if c.get("label") != code or (c.get("gene") and gene not in c["gene"]):
            continue
        for sd in c.get("strengthDescriptor", []):
            if sd.get("status") == "approved" and (strength is None or sd.get("strength") == strength):
                parts.append(f"{sd.get('text', '')} {sd.get('instructionsToUse', '')}")
    return " ".join(parts)


def close(a: float, values: set[float]) -> bool:
    return any(math.isclose(a, v, rel_tol=1e-6) for v in values)


def main(cache: Path) -> int:
    rows = [{k: (v or "").strip() for k, v in r.items()}
            for r in csv.DictReader((line for line in TABLE.open() if not line.startswith("#")), delimiter="\t")]
    errors = 0
    for r in rows:
        data = spec(cache, r["spec"])
        e = data["entContent"]
        state = [s["name"] for s in e.get("states", []) if s.get("current")]
        genes = {g["entContent"]["HGNC"]["symbol"] for g in data.get("ld", {}).get("Gene", []) if "HGNC" in g["entContent"]}
        problems = []
        if state != ["Released"]:
            problems.append(f"state {state}")
        if e.get("version") != r["version"]:
            problems.append(f"version {e.get('version')} != {r['version']}")
        if r["gene"] not in genes:
            problems.append(f"gene not in {sorted(genes)}")
        checks = [("BA1", r["ba1"], "Stand Alone"), ("BS1", r["bs1"], "Strong"),
                  ("BS1", r["bs1_supporting"], "Supporting")]
        if r["pm2"] not in ("", "absent", "ac1"):
            checks.append(("PM2", r["pm2"], r["pm2_strength"]))
        for code, value, strength in checks:
            if not value:
                continue
            text = rule_text(data, r["gene"], code, strength)
            if not text.strip():
                problems.append(f"no approved {code} {strength} text")
            elif not close(float(value), numbers(text)):
                problems.append(f"{code} {value} not in: {text[:160]!r}")
        if r["pm2"] in ("absent", "ac1"):
            text = rule_text(data, r["gene"], "PM2", r["pm2_strength"]).lower()
            want = ("absent", "zero") if r["pm2"] == "absent" else ("one or fewer", "1 allele")
            if not any(w in text for w in want):
                problems.append(f"PM2 {r['pm2']} not in: {text[:160]!r}")
        if problems:
            errors += 1
            print(f"MISMATCH {r['gene']} {r['spec']}: " + "; ".join(problems))
    print(f"{len(rows)} genes checked, {errors} with mismatches")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main(Path(sys.argv[1]).expanduser()))
