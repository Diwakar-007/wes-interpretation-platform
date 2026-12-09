"""Compare wesinterp classifications with ClinVar truth classes.

Usage: python evaluate.py truth.tsv predictions.acmg.tsv out_dir
Writes out_dir/RESULTS.md, out_dir/metrics.json and out_dir/discordant.tsv (worst errors, for review).
"""

from __future__ import annotations

import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

CLASSES = ["P/LP", "VUS", "B/LB"]
LOF = {"stop_gained", "frameshift_variant", "splice_acceptor_variant", "splice_donor_variant", "start_lost"}


def tier(label: str) -> str:
    s = label.lower()
    if "pathogenic" in s:
        return "P/LP"
    if "benign" in s:
        return "B/LB"
    return "VUS"


def consequence_group(csq: str) -> str:
    c = set(csq.split("&"))
    if c & LOF:
        return "LoF (nonsense/frameshift/canonical splice)"
    if "missense_variant" in c:
        return "missense"
    if c & {"inframe_insertion", "inframe_deletion", "stop_lost"}:
        return "in-frame indel / stop-lost"
    if "synonymous_variant" in c:
        return "synonymous"
    if c & {"splice_region_variant", "splice_polypyrimidine_tract_variant", "splice_donor_region_variant",
             "splice_donor_5th_base_variant"}:
        return "splice region (non-canonical)"
    if "intron_variant" in c:
        return "intronic"
    return "UTR / non-coding / other"


def load_predictions(path: str) -> dict[str, list[dict]]:
    preds = defaultdict(list)
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            preds[f"{row['chrom']}-{row['pos']}-{row['ref']}-{row['alt']}"].append(row)
    return preds


def pick(rows: list[dict], gene: str) -> dict:
    """One prediction per variant: the consequence in ClinVar's gene, else the most severe call."""
    for r in rows:
        if r["gene"] == gene:
            return r
    return max(rows, key=lambda r: abs(int(r["points"] or 0)))


def confusion(pairs: list[tuple[str, str]]) -> dict:
    m = {t: Counter() for t in CLASSES}
    for truth, pred in pairs:
        m[truth][pred] += 1
    n = len(pairs)
    agree = sum(m[c][c] for c in CLASSES)
    p_total = sum(m["P/LP"].values())
    b_total = sum(m["B/LB"].values())
    return {
        "n": n,
        "matrix": {t: {p: m[t][p] for p in CLASSES} for t in CLASSES},
        "agreement": agree / n if n else 0,
        "p_sensitivity": m["P/LP"]["P/LP"] / p_total if p_total else None,
        "b_sensitivity": m["B/LB"]["B/LB"] / b_total if b_total else None,
        # clinically serious errors: crossing from one side to the other
        "p_called_benign": m["P/LP"]["B/LB"],
        "b_called_pathogenic": m["B/LB"]["P/LP"],
        "p_called_vus": m["P/LP"]["VUS"],
        "p_ppv": (m["P/LP"]["P/LP"] / sum(m[t]["P/LP"] for t in CLASSES)) if sum(m[t]["P/LP"] for t in CLASSES) else None,
    }


def pct(x) -> str:
    return "n/a" if x is None else f"{100 * x:.1f}%"


def matrix_md(c: dict) -> str:
    lines = ["| ClinVar \\ wesinterp | P/LP | VUS | B/LB | total |", "|---|---:|---:|---:|---:|"]
    for t in CLASSES:
        row = c["matrix"][t]
        lines.append(f"| **{t}** | {row['P/LP']} | {row['VUS']} | {row['B/LB']} | {sum(row.values())} |")
    return "\n".join(lines)


def main() -> None:
    truth_path, pred_path, out_dir = sys.argv[1:4]
    out = Path(out_dir)
    preds = load_predictions(pred_path)

    records = []
    missing = Counter()
    with open(truth_path) as fh:
        for t in csv.DictReader(fh, delimiter="\t"):
            rows = preds.get(t["key"])
            if not rows:
                missing[t["cohort"]] += 1
                continue
            p = pick(rows, t["gene"])
            label = p.get("engine_classification") or p["classification"]   # the automated call, not reused ClinVar
            records.append({**t, "pred": tier(label), "pred_label": label,
                            "points": int(p["points"] or 0), "criteria": p["criteria"],
                            "group": consequence_group(p["consequence"]), "consequence": p["consequence"],
                            "hgvsp": p["hgvsp"], "hgvsc": p["hgvsc"], "evidence": p["evidence_detail"],
                            "pred_gene": p["gene"]})

    metrics = {"missing": dict(missing), "cohorts": {}}
    md = ["# ACMG engine validation against ClinVar", "",
          "Truth: ClinVar classifications collapsed to P/LP, VUS, B/LB. The engine never sees ClinVar's "
          "classification of the variant itself (input VCF stripped of INFO; VEP run without the ClinVar track; "
          "PS1/PM5 exclude the variant's own record).", ""]

    for cohort, title in (("expert", "Expert panel / practice guideline (3-4 stars)"),
                          ("two_star", "Two stars, random sample (multiple submitters, no conflicts)")):
        recs = [r for r in records if r["cohort"] == cohort]
        if not recs:
            continue
        c = confusion([(r["truth"], r["pred"]) for r in recs])
        metrics["cohorts"][cohort] = {"overall": c, "by_group": {}, "criteria": {}}
        md += [f"## {title}", "", f"{c['n']} variants ({missing[cohort]} could not be annotated).", "",
               matrix_md(c), "",
               f"- Exact 3-class agreement: **{pct(c['agreement'])}**",
               f"- Pathogenic variants called P/LP (sensitivity): **{pct(c['p_sensitivity'])}**; "
               f"called VUS: {c['p_called_vus']}; called B/LB: **{c['p_called_benign']}**",
               f"- Benign variants called B/LB: **{pct(c['b_sensitivity'])}**; called P/LP: **{c['b_called_pathogenic']}**",
               f"- When the engine says P/LP it is right (precision): **{pct(c['p_ppv'])}**", ""]

        md += ["### By consequence", "",
               "| Consequence | n | agreement | P/LP sens. | B/LB sens. | P→B | B→P |", "|---|---:|---:|---:|---:|---:|---:|"]
        groups = defaultdict(list)
        for r in recs:
            groups[r["group"]].append(r)
        for g, rs in sorted(groups.items(), key=lambda kv: -len(kv[1])):
            gc = confusion([(r["truth"], r["pred"]) for r in rs])
            metrics["cohorts"][cohort]["by_group"][g] = gc
            md.append(f"| {g} | {gc['n']} | {pct(gc['agreement'])} | {pct(gc['p_sensitivity'])} | "
                      f"{pct(gc['b_sensitivity'])} | {gc['p_called_benign']} | {gc['b_called_pathogenic']} |")
        md.append("")

        # per-criterion: how often it fires on truly pathogenic vs truly benign variants
        md += ["### Per criterion", "",
               "How often each criterion fires in each truth class. A good pathogenic criterion fires often on "
               "P/LP and rarely on B/LB; *precision* is the share of its firings that are on the expected side.", "",
               "| Criterion | fires on P/LP | fires on VUS | fires on B/LB | precision |", "|---|---:|---:|---:|---:|"]
        totals = Counter(r["truth"] for r in recs)
        fired = defaultdict(Counter)
        for r in recs:
            for crit in {x.split("_")[0] for x in r["criteria"].split(";") if x}:
                fired[crit][r["truth"]] += 1
        for crit in sorted(fired):
            f = fired[crit]
            benign_code = crit.startswith("B")
            right = f["B/LB"] if benign_code else f["P/LP"]
            wrong = f["P/LP"] if benign_code else f["B/LB"]
            prec = right / (right + wrong) if right + wrong else None
            metrics["cohorts"][cohort]["criteria"][crit] = {**dict(f), "precision": prec}
            md.append(f"| {crit} | {f['P/LP']} ({pct(f['P/LP'] / totals['P/LP'] if totals['P/LP'] else None)}) | "
                      f"{f['VUS']} | {f['B/LB']} ({pct(f['B/LB'] / totals['B/LB'] if totals['B/LB'] else None)}) | {pct(prec)} |")
        md.append("")

    # the serious errors, for manual review
    serious = [r for r in records if {r["truth"], r["pred"]} == {"P/LP", "B/LB"}]
    with open(out / "discordant.tsv", "w", newline="") as fh:
        cols = ["key", "cohort", "stars", "gene", "clinvar_id", "clnsig", "truth", "pred_label", "points",
                "criteria", "consequence", "hgvsc", "hgvsp", "evidence"]
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(serious)
    md += [f"Serious discordances (P/LP ↔ B/LB): {len(serious)}, listed in `discordant.tsv`.", ""]

    (out / "RESULTS.md").write_text("\n".join(md))
    (out / "metrics.json").write_text(json.dumps(metrics, indent=2))
    print("\n".join(md))


if __name__ == "__main__":
    main()
