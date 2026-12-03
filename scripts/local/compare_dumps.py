#!/usr/bin/env python3
"""Compare two solution dumps of the diffusion code (same decomposition):
   compare_dumps.py <prefixA> <prefixB>  ->  max |A-B|, max |A|, relative max error."""
import sys, glob, struct, numpy as np

def load(prefix):
    out = {}
    for fn in sorted(glob.glob(prefix + '_*.bin')):
        with open(fn, 'rb') as f:
            hdr = struct.unpack('6i', f.read(24))
            data = np.fromfile(f, dtype=np.float64)
        rank, nx, ny, nz = hdr[:4]
        assert data.size == nx * ny * nz, fn
        out[rank] = data
    assert out, 'no file for prefix ' + prefix
    return out

A, B = load(sys.argv[1]), load(sys.argv[2])
assert A.keys() == B.keys()
diff = max(np.abs(A[r] - B[r]).max() for r in A)
amax = max(np.abs(A[r]).max() for r in A)
print(f"max|A-B| = {diff:.3e}   max|A| = {amax:.3e}   relative = {diff/amax:.3e}")
