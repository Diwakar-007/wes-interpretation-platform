"""Summary of the CNV validation (03_validate.sh) as Markdown on stdout.

    python evaluate.py CNV_DIR CNV_PANEL > RESULTS.md
Standard library only.
"""

from __future__ import annotations

import csv
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

COMMON_CNV_GENES = {"UGT2B17", "UGT2B15", "UGT2B28", "GSTM1", "LCE3B", "LCE3C", "APOBEC3B", "SIGLEC14", "LILRA3",
                    "CFHR1", "CFHR3", "OR51A2", "BTNL3", "BTNL8", "RHD", "GSTT2", "GSTT2B", "LPA", "FCGR3B"}


def read_tsv(path: Path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def overlaps(a: dict, b: dict) -> bool:
    return a["chrom"] == b["chrom"] and int(a["start"]) <= int(b["end"]) and int(b["start"]) <= int(a["end"])


def genes(call: dict) -> set[str]:
    return {e.split("|")[0] for e in call["exons"].split(";") if e}


def main(cnv_dir: str, panel_dir: str) -> None:
    cnv_dir, panel_dir = Path(cnv_dir), Path(panel_dir)
    panel = read_tsv(panel_dir / "panel.tsv")
    samples = [p["sample"] for p in panel]
    calls = {s: read_tsv(cnv_dir / "calls" / f"{s}.cnv.tsv") for s in samples}
    qc = {s: read_tsv(cnv_dir / "calls" / f"{s}.cnv_qc.tsv") for s in samples}
    out = print

    out("# CNV calling: validation on GIAB exomes\n")
    out("ExomeDepth 1.1.16 on MANE Select coding exons (±10 bp), Agilent SureSelect v5 exomes from one HiSeq 2500 lane "
        "(Oslo University Hospital): HG002, HG003, HG004 (HG002's parents) and HG005, all downsampled to the same read "
        "count and processed by this pipeline (GRCh38). Each sample is called against the other three "
        "(leave-one-out); chrX only against same-sex references (HG004, the only female, gets no chrX calls). "
        "Produced by `validation/cnv/03_validate.sh`.\n")

    out("## Calls per sample\n")
    out("| Sample | Sex | References chosen (autosomes) | Correlation autosomes | chrX | Deletions | Duplications | "
        "Median exons | Single-exon |")
    out("|---|---|---|---|---|---|---|---|---|")
    for p in panel:
        s = p["sample"]
        q = {r["region"]: r for r in qc[s]}
        c = calls[s]
        n_ex = [int(x["nexons"]) for x in c]
        chrx = f"{float(q['chrX']['correlation']):.4f}" if "chrX" in q else "not called"
        out(f"| {s} | {p['sex']} | {q['autosomes']['references'].replace(',', ', ')} | "
            f"{float(q['autosomes']['correlation']):.4f} | {chrx} | {sum(x['type'] == 'deletion' for x in c)} | "
            f"{sum(x['type'] == 'duplication' for x in c)} | {statistics.median(n_ex) if n_ex else 0:g} | "
            f"{sum(n == 1 for n in n_ex)} |")

    # ---- trio consistency
    out("\n## Inheritance check (HG002 vs its parents)\n")
    auto = [c for c in calls["HG002"] if c["chrom"] != "chrX"]

    def shared(ref: str) -> int:
        return sum(any(overlaps(c, r) and c["type"] == r["type"] for r in calls[ref]) for c in auto)

    in_parent = sum(any(overlaps(c, r) and c["type"] == r["type"] for p in ("HG003", "HG004") for r in calls[p])
                    for c in auto)
    n = len(auto)
    if n:
        out(f"Of HG002's {n} autosomal calls, {in_parent} ({in_parent / n:.0%}) overlap a call of the same type in "
            f"a parent (HG003 {shared('HG003')}, HG004 {shared('HG004')}); {shared('HG005')} ({shared('HG005') / n:.0%}) "
            "overlap one in the unrelated HG005, the background expected from common CNVs. A germline CNV in HG002 must "
            "come from a parent (de novo CNVs are rare), so calls seen in neither parent are mostly false positives or "
            "inherited CNVs missed in the parent. With a three-sample panel that contains the parents, an inherited "
            "CNV also lowers the expected depth when the carrier parent is chosen as a reference, so this is a "
            "conservative check.\n")
        out("| HG002 call | Type | Exons | Ratio | BF | Genes | HG003 | HG004 | HG005 |")
        out("|---|---|---|---|---|---|---|---|---|")
        for c in sorted(auto, key=lambda c: -float(c["BF"]))[:40]:
            flags = ["yes" if any(overlaps(c, r) and c["type"] == r["type"] for r in calls[s]) else ""
                     for s in ("HG003", "HG004", "HG005")]
            out(f"| {c['chrom']}:{c['start']}-{c['end']} | {c['type']} | {c['nexons']} | {c['reads_ratio']} | "
                f"{c['BF']} | {', '.join(sorted(genes(c)))[:60]} | {' | '.join(flags)} |")
        if len(auto) > 40:
            out(f"\n({len(auto) - 40} lower-BF calls not listed.)")

    # ---- known common CNVs
    out("\n## Known common CNV genes\n")
    out("Genes with well-known common deletion/duplication polymorphisms (UGT2B17, GSTM1, LCE3B/C, APOBEC3B, ...). "
        "Calls here are expected in healthy people and are a sanity check that real CNVs are found.\n")
    out("| Sample | Gene(s) | Type | Ratio | Exons |")
    out("|---|---|---|---|---|")
    any_common = False
    for s in samples:
        for c in calls[s]:
            g = genes(c) & COMMON_CNV_GENES
            if g:
                any_common = True
                out(f"| {s} | {', '.join(sorted(g))} | {c['type']} | {c['reads_ratio']} | {c['nexons']} |")
    if not any_common:
        out("| - | none called | | | |")

    # ---- simulation
    sim = cnv_dir / "sim"
    truth = read_tsv(sim / "truth.tsv")
    base = calls["HG002"]
    out("\n## Simulated CNVs\n")
    out("Heterozygous deletions (each read kept with probability 0.5) and duplications (+50% reads, binomial) of 1, 2, "
        "3 or 5 consecutive coding exons of one gene, 100 per scenario, planted in HG002's real exon counts outside its "
        "own calls (`simulate.R`). Detected = a call of the same type overlapping the event; exact = the call covers "
        "exactly the planted exons. Extra calls = calls overlapping neither a planted event nor one of HG002's own "
        "calls.\n")
    out("| Scenario | Events | Detected | Sensitivity | Exact | Low coverage (bottom third) | High coverage (top third) "
        "| Extra calls |")
    out("|---|---|---|---|---|---|---|---|")
    by_scen = defaultdict(list)
    for t in truth:
        by_scen[t["scenario"]].append(t)
    order = [f"{t}{k}" for t in ("del", "dup") for k in (1, 2, 3, 5)]
    for scen in order:
        if scen not in by_scen:
            continue
        ev = by_scen[scen]
        sc = read_tsv(sim / "calls" / f"{scen}.cnv.tsv")
        det, exact = [], 0
        for t in ev:
            hit = [c for c in sc if c["type"] == t["type"] and overlaps(c, t)]
            det.append(bool(hit))
            exact += any(int(c["start"]) == int(t["start"]) and int(c["end"]) == int(t["end"]) for c in hit)
        reads = sorted(float(t["expected_reads"]) for t in ev)
        lo, hi = reads[len(reads) // 3], reads[2 * len(reads) // 3]
        low = [d for d, t in zip(det, ev) if float(t["expected_reads"]) <= lo]
        high = [d for d, t in zip(det, ev) if float(t["expected_reads"]) >= hi]
        extra = sum(not any(overlaps(c, t) for t in ev) and not any(overlaps(c, b) for b in base) for c in sc)
        out(f"| {scen} | {len(ev)} | {sum(det)} | {sum(det) / len(ev):.0%} | {exact / len(ev):.0%} | "
            f"{sum(low) / len(low):.0%} | {sum(high) / len(high):.0%} | {extra} |")

    # ---- classification
    cls_path = cnv_dir / "calls" / "HG002.cnv_classified.tsv"
    if cls_path.exists():
        rows = read_tsv(cls_path)
        out("\n## Classification of HG002's calls\n")
        cnt = Counter(r["classification"] for r in rows)
        out(", ".join(f"{k}: {v}" for k, v in cnt.most_common()) or "no calls")
        flagged = [r for r in rows if r["classification"] != "Uncertain significance" or r["flags"]]
        if flagged:
            out("\n| CNV | Genes | Copy number | Class | Evidence | Flags |")
            out("|---|---|---|---|---|---|")
            def cell(text: str, n: int) -> str:     # the TSV joins items with " | ", which would split the table
                text = text.replace(" | ", "; ").replace("|", "/")
                return text if len(text) <= n else text[:n - 1] + "…"
            for r in flagged[:30]:
                out(f"| {r['chrom']}:{r['start']}-{r['end']} {r['type']} | {cell(r['genes'], 60)} | {r['copy_number']} | "
                    f"{r['classification']} | {cell(r['evidence'], 140)} | {cell(r['flags'], 200)} |")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
