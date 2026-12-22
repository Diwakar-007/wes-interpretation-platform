"""Score a trio callset against GIAB v4.2.1 truth for all three samples, with the engine's own inheritance rules.

Region: where all three samples have a GIAB benchmark call (coding exons, from validation/giab/filters/*.eval.bed),
so a variant missing from a parent's truth set is a confident homozygous-reference genotype.
Truth de novo = in the proband's truth set and in neither parent's. Every proband PASS call in the region gets the
label wesinterp.trio.inheritance() gives it (before the gnomAD-frequency and cluster filters, which need annotation),
and is checked against truth.

usage: python evaluate_trio.py NAME trio.vcf.gz proband_pass.vcf.gz truth_P.vcf.gz truth_F.vcf.gz truth_M.vcf.gz \
           P F M out.json      (all VCFs restricted to the region and normalised: see evaluate.sh)
"""

from __future__ import annotations

import gzip
import json
import sys
from collections import Counter

from wesinterp.trio import inheritance, load_trio


def keys(path: str, need_pass: bool = False) -> dict[str, int]:
    """key -> number of alt copies of the first sample (0 skipped)."""
    out = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if need_pass and f[6] not in ("PASS", "."):
                continue
            gt = f[9].split(":")[0].replace("|", "/").split("/")
            n = sum(1 for a in gt if a not in (".", "0"))
            if n:
                out[f"{f[0]}-{f[1]}-{f[3]}-{f[4]}"] = n
    return out


def main() -> None:
    name, trio_vcf, proband_vcf, tp, tf, tm, p, f, m, out = sys.argv[1:11]
    truth_p, truth_f, truth_m = keys(tp), keys(tf), keys(tm)
    truth_dn = {k for k in truth_p if k not in truth_f and k not in truth_m}
    sites = load_trio(trio_vcf, p, f, m)
    calls = keys(proband_vcf, need_pass=True)

    labels = Counter()
    dn_tp, dn_fp, me_true, me_false = [], [], 0, 0
    for k in calls:
        label, _ = inheritance(sites.get(k), k.split("-")[0])
        labels[label] += 1
        if label == "de novo":
            (dn_tp if k in truth_dn else dn_fp).append(k)
        elif label == "Mendelian error":
            if k in truth_dn or (k in truth_p and truth_p[k] == 2 and not (k in truth_f and k in truth_m)):
                me_true += 1
            else:
                me_false += 1
    called_dn = set(dn_tp)
    missed = sorted(truth_dn - called_dn)
    why_missed = Counter()
    for k in missed:
        if k not in calls:
            why_missed["not called in proband"] += 1
        else:
            why_missed[inheritance(sites.get(k), k.split("-")[0])[0]] += 1
    # wrong inheritance among inherited variants: labelled de novo / error although a parent carries it in truth
    true_calls = [k for k in calls if k in truth_p]
    res = {
        "name": name,
        "proband_pass_calls": len(calls),
        "proband_true_calls": len(true_calls),
        "labels": dict(labels),
        "unknown_fraction": round(labels["unknown"] / len(calls), 4) if calls else None,
        "truth_de_novo": len(truth_dn),
        "de_novo_called": len(dn_tp) + len(dn_fp),
        "de_novo_true": len(dn_tp),
        "de_novo_false": len(dn_fp),
        "de_novo_missed": len(missed),
        "de_novo_missed_reason": dict(why_missed),
        "mendelian_error_labels": labels["Mendelian error"],
        "mendelian_error_true": me_true,
        "de_novo_true_keys": sorted(dn_tp),
        "truth_de_novo_keys": sorted(truth_dn),
        "de_novo_false_keys": sorted(dn_fp)[:50],
    }
    with open(out, "w") as fh:
        json.dump(res, fh, indent=1)
    print(json.dumps({k: v for k, v in res.items() if not k.endswith("_keys")}, indent=1))
    print("true de novo:", res["truth_de_novo_keys"])
    print("called & true:", res["de_novo_true_keys"])


if __name__ == "__main__":
    main()
