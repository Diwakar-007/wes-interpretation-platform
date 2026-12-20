"""Build interpretation/src/wesinterp/acmg/vcep_missense.tsv: which PM5 and PP2 strengths each ClinGen VCEP allows.

Reads the specifications cached by check_table.py (<cache>/docs/*.json; run that first to download them). For every
released specification, a criterion's strengths count as allowed when their descriptor is approved and marked
applicable. A gene covered by several specifications gets the union of what they allow.

usage: python validation/vcep/build_missense_table.py ~/ngs-data/annotation/cspec
"""

from __future__ import annotations

import json
import sys
from collections import defaultdict
from datetime import date
from pathlib import Path

TABLE = Path(__file__).resolve().parents[2] / "interpretation/src/wesinterp/acmg/vcep_missense.tsv"
CODES = ("PM5", "PP2")
ORDER = ("Strong", "Moderate", "Supporting")


def main(cache: Path) -> None:
    allowed: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    specs: dict[str, set[str]] = defaultdict(set)
    for p in sorted((cache / "docs").glob("*.json")):
        d = json.loads(p.read_text())["data"]
        e = d["entContent"]
        if [s["name"] for s in e.get("states", []) if s.get("current")] != ["Released"]:
            continue
        for cc in d.get("ld", {}).get("CriteriaCode", []):
            c = cc["entContent"]
            if c.get("label") not in CODES:
                continue
            ok = {sd["strength"] for sd in c.get("strengthDescriptor", [])
                  if sd.get("status") == "approved"
                  and str(sd.get("applicability", "")).lower().startswith("applicable")}
            for gene in c.get("gene", []):
                allowed[gene][c["label"]] |= ok & set(ORDER)
                allowed[gene].setdefault(c["label"], set())
                specs[gene].add(f"{d['entId']} v{e.get('version', '')}")
    lines = [
        "# PM5 / PP2 strengths allowed by ClinGen Variant Curation Expert Panels (VCEPs).",
        "# Source: ClinGen Criteria Specification Registry (https://cspec.genome.network), released specifications,",
        f"# approved and applicable strength descriptors; built {date.today()} by validation/vcep/build_missense_table.py.",
        "# '-' = the panel marks the criterion not applicable; an empty cell = the specification does not cover it.",
        "gene\tspecs\tpm5\tpp2",
    ]
    for gene in sorted(allowed):
        cells = []
        for code in CODES:
            if code not in allowed[gene]:
                cells.append("")
            else:
                s = [x for x in ORDER if x in allowed[gene][code]]
                cells.append(",".join(s) if s else "-")
        lines.append("\t".join([gene, ";".join(sorted(specs[gene])), *cells]))
    TABLE.write_text("\n".join(lines) + "\n")
    print(f"{len(allowed)} genes -> {TABLE}")


if __name__ == "__main__":
    main(Path(sys.argv[1]).expanduser())
