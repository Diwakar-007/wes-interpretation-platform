"""Read a VEP-annotated VCF into Variant objects (one per variant allele per PICKed gene consequence)."""

from __future__ import annotations

import math
import re
from collections.abc import Iterator
from pathlib import Path
from urllib.parse import unquote

from .config import GNOMAD_AN, POPMAX_POPULATIONS
from .models import Variant


def _max_float(value: str | None) -> float | None:
    """VEP joins multiple values with '&' (e.g. several co-located known variants). Take the max."""
    if not value:
        return None
    numbers = []
    for part in value.split("&"):
        try:
            numbers.append(float(part))
        except ValueError:
            continue
    return max(numbers) if numbers else None


def _strip_hgvs(value: str) -> str:
    """'ENST00000318948.7:c.2987A>C' -> 'c.2987A>C'; also decode %3D -> '='."""
    return unquote(value.split(":", 1)[1]) if ":" in value else unquote(value)


def csq_fields_from_header(description: str) -> list[str]:
    m = re.search(r"Format: ([^\"]+)", description)
    if not m:
        raise ValueError("CSQ header has no 'Format:' field list; is this a VEP VCF?")
    return m.group(1).strip().split("|")


def _poisson_cdf(k: int, lam: float) -> float:
    term = total = math.exp(-lam)
    for i in range(1, k + 1):
        term *= lam / i
        total += term
    return total


def faf95(ac: int, an: int) -> float:
    """gnomAD filtering allele frequency: the highest true AF at which `ac` or more alleles would still be seen in
    `an` with probability 0.05 (one-sided 95% lower bound of a Poisson). 0 for ac = 0."""
    if ac <= 0 or an <= 0:
        return 0.0
    if ac > 50:                         # Wilson-Hilferty approximation (exp(-lambda) underflows for large counts)
        return ac * (1 - 1 / (9 * ac) - 1.6449 / (3 * math.sqrt(ac))) ** 3 / an
    lo, hi = 0.0, ac + 10 * math.sqrt(ac) + 10
    for _ in range(100):
        mid = (lo + hi) / 2
        if _poisson_cdf(ac - 1, mid) > 0.95:
            lo = mid
        else:
            hi = mid
    return lo / an


def gnomad_counts(csq: dict[str, str]) -> tuple[float | None, int | None]:
    """(popmax filtering AF, allele count over the continental populations) estimated from VEP's per-population
    AFs and the typical allele numbers in config.GNOMAD_AN. Allele count is the larger of exomes and genomes."""
    fafs, counts = [], {}
    for (src, pop), an in GNOMAD_AN.items():
        af = _max_float(csq.get(f"gnomAD{src}_{pop}_AF"))
        if af is None:
            continue
        ac = max(1, round(af * an)) if af > 0 else 0
        fafs.append(faf95(ac, an))
        counts[src] = counts.get(src, 0) + ac
    return (max(fafs) if fafs else None), (max(counts.values()) if counts else None)


def variant_from_csq(chrom: str, pos: int, ref: str, alt: str, genotype: str, csq: dict[str, str]) -> Variant:
    popmax_faf, gnomad_ac = gnomad_counts(csq)
    popmax_values = [
        _max_float(csq.get(f"gnomAD{src}_{pop}_AF"))
        for src in ("e", "g") for pop in POPMAX_POPULATIONS
    ]
    popmax_values = [v for v in popmax_values if v is not None]
    overall = [v for v in (_max_float(csq.get("gnomADe_AF")), _max_float(csq.get("gnomADg_AF"))) if v is not None]
    return Variant(
        chrom=chrom, pos=pos, ref=ref, alt=alt, genotype=genotype,
        gene=csq.get("SYMBOL", ""),
        transcript=csq.get("MANE_SELECT") or csq.get("Feature", ""),
        biotype=csq.get("BIOTYPE", ""),
        consequence=[c for c in csq.get("Consequence", "").split("&") if c],
        hgvsc=_strip_hgvs(csq.get("HGVSc", "")),
        hgvsp=_strip_hgvs(csq.get("HGVSp", "")),
        exon=csq.get("EXON", ""),
        popmax_af=max(popmax_values) if popmax_values else (max(overall) if overall else None),
        gnomad_af=max(overall) if overall else None,
        popmax_faf=popmax_faf, gnomad_ac=gnomad_ac,
        revel=_max_float(csq.get("REVEL")),
        am_class=csq.get("am_class", ""),
        am_score=_max_float(csq.get("am_pathogenicity")),
        clinvar_sig=csq.get("ClinVar_CLNSIG", ""),
        clinvar_review=csq.get("ClinVar_CLNREVSTAT", ""),
        clinvar_disease=csq.get("ClinVar_CLNDN", "").replace("_", " "),
        rsid="&".join(x for x in csq.get("Existing_variation", "").split("&") if x.startswith("rs")),
    )


def read_vep_vcf(path: str | Path, pass_only: bool = True, picked_only: bool = True) -> Iterator[Variant]:
    from cyvcf2 import VCF   # imported here so the rest of the package works without cyvcf2

    vcf = VCF(str(path))
    fields = csq_fields_from_header(vcf.get_header_type("CSQ")["Description"])
    for rec in vcf:
        if pass_only and rec.FILTER is not None:      # cyvcf2: None means PASS
            continue
        gt = rec.genotypes[0] if rec.genotypes else [-1, -1, False]
        alleles = ["." if a < 0 else str(a) for a in gt[:-1]]
        genotype = ("|" if gt[-1] else "/").join(alleles)
        csq_raw = rec.INFO.get("CSQ")
        if not csq_raw:
            continue
        entries = [dict(zip(fields, e.split("|"))) for e in csq_raw.split(",")]
        for csq in entries:
            if picked_only and csq.get("PICK") != "1":
                continue
            if not csq.get("REVEL"):
                csq["REVEL"] = shared_revel(csq, entries)
            yield variant_from_csq(rec.CHROM, rec.POS, rec.REF, rec.ALT[0], genotype, csq)


def shared_revel(csq: dict[str, str], entries: list[dict[str, str]]) -> str:
    """REVEL scores a genomic missense change, but VEP's REVEL plugin only fills it in for the Ensembl transcripts listed
    in the REVEL file (an older Ensembl release). A newer MANE Select transcript then gets no score, which left ~21% of
    missense variants in the ClinVar validation without PP3/BP4. Reuse the score from another transcript of the same
    allele with the same amino-acid change."""
    aa = csq.get("Amino_acids", "")
    if "/" not in aa:
        return ""
    scores = [s for e in entries if e is not csq and e.get("Allele") == csq.get("Allele")
              and e.get("Amino_acids") == aa and (s := _max_float(e.get("REVEL"))) is not None]
    return str(max(scores)) if scores else ""
