"""Tandem-repeat context of in-frame indels, for PM4 / BP3 (ACMG 2015: PM4 applies to in-frame indels in a
non-repeat region; BP3 to in-frame indels in a repetitive region).

`find_tract` is pure (sequence in, repeat out) so it can be tested without a genome. `annotate_repeats` reads the
reference around each in-frame indel with pysam, which also opens the bgzip-compressed FASTA of the hosted bundle.
"""

from __future__ import annotations

from collections.abc import Iterable

from .config import DEFAULT_THRESHOLDS, Thresholds
from .models import Variant

INFRAME = {"inframe_insertion", "inframe_deletion"}
FLANK = 120     # bp of reference read on each side of the indel


def _extend(seq: str, s: int, k: int) -> tuple[int, int]:
    """Bounds [i, j) of the perfect tandem run of the unit seq[s:s+k] that contains position s."""
    u = seq[s:s + k]
    i, j = s, s + k
    while i - k >= 0 and seq[i - k:i] == u:
        i -= k
    while seq[j:j + k] == u:
        j += k
    return i, j


def find_tract(seq: str, a: int, b: int, inserted: str = "",
               t: Thresholds = DEFAULT_THRESHOLDS) -> tuple[str, int] | None:
    """Longest tandem repeat (unit 1..t.repeat_max_unit bp, >= t.repeat_min_copies copies, >= t.repeat_min_bp bp)
    in `seq` that the indel falls in, as (unit, copies), or None.
      deletion  [a, b): the deleted bases; the tract must cover at least half of them.
      insertion at a (b == a): the tract must contain position a and `inserted` must be made of its unit."""
    best: tuple[int, str, int] | None = None
    for k in range(1, t.repeat_max_unit + 1):
        for s in range(max(0, a - k), max(a, b) + 1):
            u = seq[s:s + k]
            if len(u) < k or "N" in u:
                continue
            i, j = _extend(seq, s, k)
            copies = (j - i) // k
            if copies < t.repeat_min_copies or j - i < t.repeat_min_bp:
                continue
            if b > a:
                if min(j, b) - max(i, a) < (b - a) / 2:
                    continue
            elif not (i <= a <= j and inserted and inserted in u * (len(inserted) // k + 2)):
                continue
            if best is None or j - i > best[0]:
                best = (j - i, u, copies)
    return (best[1], best[2]) if best else None


def describe(unit: str, copies: int) -> str:
    return f"({unit})x{copies}"


def annotate_repeats(variants: Iterable[Variant], fasta: str, t: Thresholds = DEFAULT_THRESHOLDS) -> list[Variant]:
    """Set Variant.repeat for in-frame indels ("" when not in a repeat). Other records are left unchecked."""
    import pysam

    fa = pysam.FastaFile(fasta)
    cache: dict[str, str] = {}
    out = []
    for v in variants:
        if set(v.consequence) & INFRAME and len(v.ref) != len(v.alt) and v.ref[:1] == v.alt[:1]:
            if v.key not in cache:
                cache[v.key] = _check(fa, v, t)
            v.repeat = cache[v.key]
        out.append(v)
    return out


def _check(fa, v: Variant, t: Thresholds) -> str:
    start0 = v.pos            # 0-based index of the first base after the VCF anchor base
    lo = max(0, start0 - FLANK)
    n = max(len(v.ref), len(v.alt)) - 1
    try:
        seq = fa.fetch(v.chrom, lo, start0 + n + FLANK).upper()
    except (KeyError, ValueError):
        return ""
    a = start0 - lo
    if len(v.ref) > len(v.alt):                       # deletion of ref[1:]
        hit = find_tract(seq, a, a + n, t=t)
    else:                                             # insertion of alt[1:] after the anchor
        hit = find_tract(seq, a, a, inserted=v.alt[1:].upper(), t=t)
    return describe(*hit) if hit else ""
