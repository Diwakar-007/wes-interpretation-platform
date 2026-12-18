"""Exon targets for ExomeDepth: one interval per MANE Select coding exon (its CDS part, +/-10 bp), chr1-22 and chrX.

    python cnv/make_targets.py MANE.GRCh38.vX.ensembl_genomic.gtf.gz out.bed

BED name column: GENE|TRANSCRIPT|coding exon number|coding exons in transcript|CDS bp in this exon.
Coding exons are numbered 5'->3' along the transcript (descending genomic order on the minus strand); the CDS bp let
the CNV classifier tell in-frame from frameshifting deletions. Standard library only.
"""

from __future__ import annotations

import gzip
import re
import sys
from collections import defaultdict

PAD = 10
CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX"}


def main(gtf: str, out: str) -> None:
    cds: dict[tuple[str, str], list[tuple[str, int, int, str]]] = defaultdict(list)
    with gzip.open(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] != "CDS" or f[0] not in CHROMS:
                continue
            gene = re.search(r'gene_name "([^"]+)"', f[8]).group(1)
            tx = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
            cds[(gene, tx)].append((f[0], int(f[3]) - 1, int(f[4]), f[6]))   # 0-based half-open
    rows = []
    for (gene, tx), parts in cds.items():
        parts.sort(key=lambda p: p[1])
        n = len(parts)
        for i, (chrom, s, e, strand) in enumerate(parts):
            number = i + 1 if strand == "+" else n - i
            rows.append((chrom, max(0, s - PAD), e + PAD, f"{gene}|{tx}|{number}|{n}|{e - s}"))
    order = {f"chr{i}": i for i in range(1, 23)} | {"chrX": 23}
    rows.sort(key=lambda r: (order[r[0]], r[1], r[2]))
    with open(out, "w") as fh:
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    print(f"{len(rows)} coding-exon targets, {len({k[0] for k in cds})} genes -> {out}", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
