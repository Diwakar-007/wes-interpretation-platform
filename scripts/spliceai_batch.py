"""Batched SpliceAI scoring: the same models, annotation and delta-score arithmetic as `spliceai` 1.3.1
(spliceai/utils.py get_delta_scores), but many sequences per model call instead of ten single-sequence
`predict()` calls per variant. On a laptop CPU the official CLI spends most of its ~1.7 s per variant on Keras
call overhead; batching removes it. Output is the same VCF INFO format (SpliceAI=ALT|GENE|DS_AG|DS_AL|DS_DG|DS_DL|
DP_AG|DP_AL|DP_DG|DP_DL), checked against the official CLI (deploy/../scripts/check_spliceai_batch.sh).

Run in the `spliceai` env:
    python scripts/spliceai_batch.py -I in.vcf -O out.vcf -R GRCh38.fa [-D 50] [--batch 16]
"""

from __future__ import annotations

import argparse
import logging
import sys

import numpy as np
import pysam
from spliceai.utils import Annotator, normalise_chrom, one_hot_encode


def prepare(record, ann, dist_var):
    """Yield (alt, gene, strand, dist_ann, ref_len, alt_len, x_ref, x_alt) jobs, or ready-made score strings for
    records SpliceAI itself does not score (mirrors get_delta_scores' checks)."""
    cov = 2 * dist_var + 1
    wid = 10000 + cov
    genes, strands, idxs = ann.get_name_and_strand(record.chrom, record.pos)
    if len(idxs) == 0:
        return
    chrom = normalise_chrom(record.chrom, list(ann.ref_fasta.keys())[0])
    try:
        seq = ann.ref_fasta[chrom][record.pos - wid // 2 - 1:record.pos + wid // 2].seq
    except (IndexError, ValueError):
        return
    if seq[wid // 2:wid // 2 + len(record.ref)].upper() != record.ref or len(seq) != wid:
        return
    if len(record.ref) > 2 * dist_var:
        return
    for alt in record.alts:
        for i in range(len(idxs)):
            if any(ch in alt for ch in ".-*<>"):
                continue
            if len(record.ref) > 1 and len(alt) > 1:
                yield f"{alt}|{genes[i]}|.|.|.|.|.|.|.|."
                continue
            dist_ann = ann.get_pos_data(idxs[i], record.pos)
            pad = [max(wid // 2 + dist_ann[0], 0), max(wid // 2 - dist_ann[1], 0)]
            x_ref = "N" * pad[0] + seq[pad[0]:wid - pad[1]] + "N" * pad[1]
            x_alt = x_ref[:wid // 2] + str(alt) + x_ref[wid // 2 + len(record.ref):]
            x_ref, x_alt = one_hot_encode(x_ref), one_hot_encode(x_alt)
            if strands[i] == "-":
                x_ref, x_alt = x_ref[::-1, ::-1], x_alt[::-1, ::-1]
            yield (alt, genes[i], strands[i], dist_ann, len(record.ref), len(alt), x_ref, x_alt)


def predict(ann, xs: list[np.ndarray]) -> list[np.ndarray]:
    """Mean of the 5 models for equal-length sequences, in one batch per model."""
    x = np.stack(xs).astype(np.float32)
    y = np.mean([m.predict_on_batch(x) for m in ann.models], axis=0)
    return list(y)


def finish(job, y_ref, y_alt, dist_var, mask) -> str:
    """Delta scores exactly as get_delta_scores computes them (y arrays without the batch axis)."""
    alt, gene, strand, dist_ann, ref_len, alt_len = job[:6]
    cov = 2 * dist_var + 1
    y_ref, y_alt = y_ref[None], y_alt[None]
    if strand == "-":
        y_ref, y_alt = y_ref[:, ::-1], y_alt[:, ::-1]
    del_len = max(ref_len - alt_len, 0)
    if ref_len > 1 and alt_len == 1:
        y_alt = np.concatenate([y_alt[:, :cov // 2 + alt_len], np.zeros((1, del_len, 3)),
                                y_alt[:, cov // 2 + alt_len:]], axis=1)
    elif ref_len == 1 and alt_len > 1:
        y_alt = np.concatenate([y_alt[:, :cov // 2], np.max(y_alt[:, cov // 2:cov // 2 + alt_len], axis=1)[:, None, :],
                                y_alt[:, cov // 2 + alt_len:]], axis=1)
    y = np.concatenate([y_ref, y_alt])
    idx_pa = (y[1, :, 1] - y[0, :, 1]).argmax()
    idx_na = (y[0, :, 1] - y[1, :, 1]).argmax()
    idx_pd = (y[1, :, 2] - y[0, :, 2]).argmax()
    idx_nd = (y[0, :, 2] - y[1, :, 2]).argmax()
    mask_pa = np.logical_and((idx_pa - cov // 2 == dist_ann[2]), mask)
    mask_na = np.logical_and((idx_na - cov // 2 != dist_ann[2]), mask)
    mask_pd = np.logical_and((idx_pd - cov // 2 == dist_ann[2]), mask)
    mask_nd = np.logical_and((idx_nd - cov // 2 != dist_ann[2]), mask)
    return "{}|{}|{:.2f}|{:.2f}|{:.2f}|{:.2f}|{}|{}|{}|{}".format(
        alt, gene,
        (y[1, idx_pa, 1] - y[0, idx_pa, 1]) * (1 - mask_pa), (y[0, idx_na, 1] - y[1, idx_na, 1]) * (1 - mask_na),
        (y[1, idx_pd, 2] - y[0, idx_pd, 2]) * (1 - mask_pd), (y[0, idx_nd, 2] - y[1, idx_nd, 2]) * (1 - mask_nd),
        idx_pa - cov // 2, idx_na - cov // 2, idx_pd - cov // 2, idx_nd - cov // 2)


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("-I", required=True)
    p.add_argument("-O", required=True)
    p.add_argument("-R", required=True)
    p.add_argument("-A", default="grch38")
    p.add_argument("-D", type=int, default=50)
    p.add_argument("-M", type=int, default=0)
    p.add_argument("--batch", type=int, default=16, help="variants per model call (2 sequences each)")
    a = p.parse_args()
    logging.basicConfig(level=logging.WARNING)

    vin = pysam.VariantFile(a.I)
    header = vin.header
    header.add_line('##INFO=<ID=SpliceAI,Number=.,Type=String,Description="SpliceAIv1.3.1 variant annotation '
                    '(batched scorer). These include delta scores (DS) and delta positions (DP) for acceptor gain (AG), '
                    'acceptor loss (AL), donor gain (DG), and donor loss (DL). '
                    'Format: ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|DP_AL|DP_DG|DP_DL">')
    vout = pysam.VariantFile(a.O, "w", header=header)
    ann = Annotator(a.R, a.A)

    records = list(vin)
    results: list[list[str]] = [[] for _ in records]
    pending: list[tuple[int, int, tuple]] = []        # (record index, slot, job) for SNV-length jobs
    n_jobs = 0

    def flush():
        if not pending:
            return
        ys = predict(ann, [j[2][6] for j in pending] + [j[2][7] for j in pending])
        k = len(pending)
        for n, (ri, slot, job) in enumerate(pending):
            results[ri][slot] = finish(job, ys[n], ys[k + n], a.D, a.M)
        pending.clear()

    for ri, rec in enumerate(records):
        for job in prepare(rec, ann, a.D):
            slot = len(results[ri])
            if isinstance(job, str):
                results[ri].append(job)
                continue
            results[ri].append("")
            n_jobs += 1
            if job[6].shape == job[7].shape:          # SNV: batch with others
                pending.append((ri, slot, job))
                if len(pending) >= a.batch:
                    flush()
            else:                                     # indel: ref and alt differ in length
                y_ref = predict(ann, [job[6]])[0]
                y_alt = predict(ann, [job[7]])[0]
                results[ri][slot] = finish(job, y_ref, y_alt, a.D, a.M)
        if ri % 500 == 0:
            print(f"  {ri}/{len(records)} records", file=sys.stderr, flush=True)
    flush()

    for rec, scores in zip(records, results):
        if scores:
            rec.info["SpliceAI"] = scores
        vout.write(rec)
    vout.close()
    print(f"scored {n_jobs} variant-gene pairs in {len(records)} records", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
