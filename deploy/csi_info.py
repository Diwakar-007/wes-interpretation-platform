"""Print the tabix configuration stored in a .csi index (seq/begin/end columns), so a subset can be re-indexed identically."""
import gzip
import struct
import sys

with gzip.open(sys.argv[1], "rb") as fh:
    magic = fh.read(4)
    min_shift, depth, l_aux = struct.unpack("<iii", fh.read(12))
    aux = fh.read(l_aux)
fmt, col_seq, col_beg, col_end, meta, skip = struct.unpack("<iiiiii", aux[:24])
print(f"magic={magic!r} min_shift={min_shift} depth={depth} format={fmt} seq={col_seq} beg={col_beg} "
      f"end={col_end} meta={chr(meta)!r} skip={skip}")
