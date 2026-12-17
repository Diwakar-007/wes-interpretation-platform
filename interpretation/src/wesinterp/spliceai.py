"""SpliceAI splice predictions (Jaganathan et al. 2019), scored locally for the variants where they matter.

Illumina's precomputed genome-wide scores need a BaseSpace login and tens of GB, so the pipeline runs the SpliceAI
model itself on a small subset:
  1. `select_variants` writes a sites-only VCF of the candidates: rare (popmax AF < 1% or absent) variants in
     protein-coding genes that are not already null variants (stop/frameshift/canonical splice are PVS1's job).
  2. `spliceai -I select.vcf -O scores.vcf -R GRCh38.fa -A grch38 -D 50` (separate conda env, TensorFlow on CPU).
  3. `load_scores` reads the SpliceAI INFO field back; `annotate` attaches the max delta score to each Variant.

Thresholds follow the ClinGen SVI splicing subgroup (Walker et al. 2023, AJHG 110:1046): >= 0.2 supports a
splicing impact (PP3), <= 0.1 supports none (BP4 / BP7).
"""

from __future__ import annotations

import gzip
from collections.abc import Iterable
from pathlib import Path

from .models import Variant

NULL_CONSEQUENCES = {"stop_gained", "frameshift_variant", "splice_acceptor_variant", "splice_donor_variant"}
OUTSIDE_GENE = {"intergenic_variant", "upstream_gene_variant", "downstream_gene_variant"}
DS_NAMES = ("acceptor gain", "acceptor loss", "donor gain", "donor loss")


def wants_spliceai(v: Variant, max_af: float = 0.01) -> bool:
    """True if a splice prediction can change this record's ACMG evidence."""
    if v.biotype != "protein_coding" or not v.consequence:
        return False
    if set(v.consequence) & NULL_CONSEQUENCES or set(v.consequence) <= OUTSIDE_GENE:
        return False
    return v.popmax_af is None or v.popmax_af < max_af


def select_variants(vep_vcf: str | Path, out_vcf: str | Path, max_af: float = 0.01, pass_only: bool = True) -> int:
    """Write the SpliceAI candidates as a sites-only VCF (contig lines copied so pysam can write records)."""
    from cyvcf2 import VCF

    from .vcf_reader import read_vep_vcf
    contigs = [line for line in VCF(str(vep_vcf)).raw_header.splitlines() if line.startswith("##contig")]
    seen: set[str] = set()
    rows: list[str] = []
    for v in read_vep_vcf(vep_vcf, pass_only=pass_only):
        if v.key in seen or not wants_spliceai(v, max_af):
            continue
        seen.add(v.key)
        rows.append(f"{v.chrom}\t{v.pos}\t.\t{v.ref}\t{v.alt}\t.\t.\t.")
    with open(out_vcf, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n" + "".join(c + "\n" for c in contigs))
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        fh.writelines(r + "\n" for r in rows)
    return len(rows)


def parse_info(info: str) -> dict[str, tuple[float, str]]:
    """'SpliceAI=A|GENE|0.00|0.91|0.00|0.02|-2|-1|34|5' -> {'GENE': (0.91, 'acceptor loss 0.91 at -1 bp')}."""
    out: dict[str, tuple[float, str]] = {}
    for field in info.split(";"):
        if not field.startswith("SpliceAI="):
            continue
        for entry in field[len("SpliceAI="):].split(","):
            parts = entry.split("|")
            if len(parts) < 10 or parts[2] == ".":
                continue
            scores = [float(x) for x in parts[2:6]]
            i = max(range(4), key=lambda k: scores[k])
            note = f"{DS_NAMES[i]} {scores[i]:.2f} at {int(parts[6 + i]):+d} bp"
            if parts[1] not in out or scores[i] > out[parts[1]][0]:
                out[parts[1]] = (scores[i], note)
    return out


def load_scores(path: str | Path) -> dict[str, dict[str, tuple[float, str]]]:
    """Variant key ('chr-pos-ref-alt') -> gene -> (max delta score, description)."""
    opener = gzip.open if str(path).endswith(".gz") else open
    scores: dict[str, dict[str, tuple[float, str]]] = {}
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            chrom, pos, _id, ref, alt, _q, _f, info = line.rstrip("\n").split("\t")[:8]
            parsed = parse_info(info)
            if parsed:
                scores[f"{chrom}-{pos}-{ref}-{alt}"] = parsed
    return scores


def annotate(variants: Iterable[Variant], scores: dict[str, dict[str, tuple[float, str]]]) -> list[Variant]:
    """Set Variant.spliceai / spliceai_note. SpliceAI's GENCODE symbols can differ from VEP's (renamed genes),
    so when the gene is not found the highest score at the site is used."""
    out = []
    for v in variants:
        per_gene = scores.get(v.key)
        if per_gene:
            v.spliceai, v.spliceai_note = per_gene.get(v.gene) or max(per_gene.values())
        out.append(v)
    return out
