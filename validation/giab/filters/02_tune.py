"""Tune hard-filter thresholds on HG002 and test them on HG003, HG004 and HG005.

Inputs: the hap.py runs from 01_label.sh (every call labelled TP/FP within each sample's evaluation region) and the
pipeline's filtered VCFs (the GATK annotations). Thresholds are chosen on HG002 alone by coordinate ascent on F1,
separately for SNVs and indels, over the features GATK annotates plus allele balance and genotype quality. The other
three samples are only used to report the result.

usage: python validation/giab/filters/02_tune.py ~/ngs-data/validation/giab/filters
"""

from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
from cyvcf2 import VCF

QUERIES = {
    "HG002": "~/ngs-data/runs/giab_hg002/HG002/vcf/HG002.filtered.vcf.gz",
    "HG003": "~/ngs-data/runs/giab_panel/HG003/vcf/HG003.filtered.vcf.gz",
    "HG004": "~/ngs-data/runs/giab_panel/HG004/vcf/HG004.filtered.vcf.gz",
    "HG005": "~/ngs-data/runs/giab_panel/HG005/vcf/HG005.filtered.vcf.gz",
}
TRAIN, TEST = "HG002", ("HG003", "HG004", "HG005")
# feature -> direction: "min" = filter values below the threshold, "max" = filter values above it
FEATURES = {"QD": "min", "QUAL": "min", "FS": "max", "SOR": "max", "MQ": "min", "MQRankSum": "min",
            "ReadPosRankSum": "min", "GQ": "min", "AB": "min", "DP": "min"}
GATK = {   # the pipeline's current hard filters (pipeline/modules/hard_filter.nf)
    "SNP": {"QD": 2.0, "QUAL": 30.0, "SOR": 3.0, "FS": 60.0, "MQ": 40.0, "MQRankSum": -12.5, "ReadPosRankSum": -8.0},
    "INDEL": {"QD": 2.0, "QUAL": 30.0, "FS": 200.0, "ReadPosRankSum": -20.0},
}


# Tuned values rounded to round numbers (less fitted to HG002): the filters the pipeline uses.
ROUNDED = {
    "SNP": {"QD": 3.5, "QUAL": 30.0, "FS": 60.0, "MQRankSum": -5.0, "ReadPosRankSum": -8.0, "AB": 0.2},
    "INDEL": {"QD": 4.5, "QUAL": 80.0, "FS": 200.0, "MQRankSum": -5.5, "ReadPosRankSum": -20.0, "AB": 0.25},
}


def features(path: str) -> dict[tuple, dict]:
    out = {}
    for v in VCF(str(Path(path).expanduser())):
        if not v.ALT:
            continue
        f = {k: v.INFO.get(k) for k in ("QD", "FS", "SOR", "MQ", "MQRankSum", "ReadPosRankSum", "DP")}
        f["QUAL"] = v.QUAL
        f["GQ"] = float(v.gt_quals[0]) if v.gt_quals[0] >= 0 else None
        ad = v.format("AD")
        gt = v.genotypes[0][:2]
        het = sorted(gt) == [0, 1]
        f["AB"] = None
        if ad is not None and het and ad[0][0] >= 0 and ad[0][1] >= 0 and ad[0][0] + ad[0][1] > 0:
            f["AB"] = ad[0][1] / (ad[0][0] + ad[0][1])
        f["PASS"] = v.FILTER is None
        out[(v.CHROM, v.POS, v.REF, v.ALT[0])] = f
    return out


def labels(happy_vcf: Path) -> list[tuple]:
    """(chrom, pos, ref, alt, type, TP?) for every query call in the evaluation region."""
    rows = []
    vcf = VCF(str(happy_vcf))
    qi = vcf.samples.index("QUERY")
    for v in vcf:
        bd = v.format("BD")[qi] if v.format("BD") is not None else ""
        bvt = v.format("BVT")[qi] if v.format("BVT") is not None else ""
        if bd not in ("TP", "FP") or bvt not in ("SNP", "INDEL"):
            continue
        gt = v.genotypes[qi][:2]
        alts = sorted({a for a in gt if a > 0})
        for a in alts or [1]:
            if a <= len(v.ALT):
                rows.append((v.CHROM, v.POS, v.REF, v.ALT[a - 1], bvt, bd == "TP"))
    return rows


def dataset(sample: str, d: Path):
    feats = features(QUERIES[sample])
    by_pos = {}
    for k in feats:
        by_pos.setdefault((k[0], k[1]), k)
    data = {"SNP": [], "INDEL": []}
    unmatched = 0
    for chrom, pos, ref, alt, t, tp in labels(d / f"{sample}.vcf.gz"):
        k = (chrom, pos, ref, alt)
        if k not in feats:
            k = by_pos.get((chrom, pos))
        if k is None:
            unmatched += 1
            continue
        data[t].append((feats[k], tp))
    summary = {r["Type"]: r for r in csv.DictReader(open(d / f"{sample}.summary.csv")) if r["Filter"] == "ALL"}
    truth_total = {t: int(summary[t]["TRUTH.TOTAL"]) for t in ("SNP", "INDEL")}
    return data, truth_total, unmatched


def matrix(rows):
    x = np.array([[np.nan if r[0].get(f) is None else float(r[0][f]) for f in FEATURES] for r in rows])
    y = np.array([r[1] for r in rows], dtype=bool)
    gatk_pass = np.array([r[0]["PASS"] for r in rows], dtype=bool)
    return x, y, gatk_pass


def keep(x, thresholds):
    """Pass mask: a call fails if any thresholded feature is on the wrong side; missing values pass (as GATK)."""
    ok = np.ones(len(x), dtype=bool)
    for i, (f, direction) in enumerate(FEATURES.items()):
        t = thresholds.get(f)
        if t is None:
            continue
        col = x[:, i]
        bad = (col < t) if direction == "min" else (col > t)
        ok &= ~(bad & ~np.isnan(col))
    return ok


def metrics(passed, y, truth_total):
    tp, fp = int((passed & y).sum()), int((passed & ~y).sum())
    recall = tp / truth_total if truth_total else 0.0
    precision = tp / (tp + fp) if tp + fp else 0.0
    f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
    return {"TP": tp, "FP": fp, "FN": truth_total - tp, "recall": recall, "precision": precision, "F1": f1}


def tune(x, y, truth_total, start):
    best = dict(start)
    best_f1 = metrics(keep(x, best), y, truth_total)["F1"]
    for _ in range(4):
        improved = False
        for i, f in enumerate(FEATURES):
            col = x[:, i][~np.isnan(x[:, i])]
            if len(col) == 0:
                continue
            candidates = [None] + sorted(set(np.round(np.quantile(col, np.linspace(0, 1, 101)), 4)))
            for t in candidates:
                trial = dict(best)
                trial[f] = t
                f1 = metrics(keep(x, trial), y, truth_total)["F1"]
                if f1 > best_f1 + 1e-6:
                    best, best_f1, improved = trial, f1, True
        if not improved:
            break
    return {k: (None if v is None else float(v)) for k, v in best.items() if v is not None}


def main(d: Path):
    global TEST
    TEST = tuple(s for s in TEST if (d / f"{s}.summary.csv").exists())     # samples labelled so far
    data = {s: dataset(s, d) for s in (TRAIN, *TEST)}
    for s, (_, _, unmatched) in data.items():
        print(f"{s}: {sum(len(v) for v in data[s][0].values())} labelled calls, {unmatched} not matched to the VCF")
    tuned, report = {}, {}
    for t in ("SNP", "INDEL"):
        x, y, _ = matrix(data[TRAIN][0][t])
        tuned[t] = tune(x, y, data[TRAIN][1][t], GATK[t])
        print(f"{t} thresholds tuned on {TRAIN}: {tuned[t]}")
        for s in (TRAIN, *TEST):
            xs, ys, gp = matrix(data[s][0][t])
            report[(s, t)] = {"gatk": metrics(gp, ys, data[s][1][t]),
                              "gatk_recomputed": metrics(keep(xs, GATK[t]), ys, data[s][1][t]),
                              "tuned": metrics(keep(xs, tuned[t]), ys, data[s][1][t]),
                              "rounded": metrics(keep(xs, ROUNDED[t]), ys, data[s][1][t])}
    print(f"\n{'sample':7} {'type':6} {'filter':16} {'TP':>6} {'FP':>5} {'FN':>5} {'recall':>7} {'prec.':>7} {'F1':>7}")
    for (s, t), r in report.items():
        for name in ("gatk", "gatk_recomputed", "tuned", "rounded"):
            m = r[name]
            print(f"{s:7} {t:6} {name:16} {m['TP']:6} {m['FP']:5} {m['FN']:5} {m['recall']:7.4f} {m['precision']:7.4f} {m['F1']:7.4f}")
    json.dump({"thresholds": tuned, "results": {f"{s} {t}": r for (s, t), r in report.items()}},
              open(d / "tuned.json", "w"), indent=1)


if __name__ == "__main__":
    main(Path(sys.argv[1]).expanduser())
