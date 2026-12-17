# Round 11a: dump the K^4 base-point geometry (round11a_core.Geometry) as int32 binary for round11a_anneal.cpp,
# and convert annealer output (text alpha table) to .npy.
# Usage: python round11a_dump.py geom q outfile
#        python round11a_dump.py tonpy q alpha.txt out.npy
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round11a_core import Geometry  # noqa: E402

if sys.argv[1] == "geom":
    q = int(sys.argv[2])
    G = Geometry(q)
    nB, nV = G.star_idx.shape
    nd = q - 1
    KB = ((G.t * q + G.yF) * q) * q + G.wF          # key without z; z enters as z*q
    with open(sys.argv[3], "wb") as f:
        np.array([q, nB, nV, nd], dtype=np.int32).tofile(f)
        G.F.A.astype(np.int32).tofile(f)
        G.F.M.astype(np.int32).tofile(f)
        G.star_idx.astype(np.int32).tofile(f)
        G.sec_idx.astype(np.int32).tofile(f)
        np.ascontiguousarray(G.u).astype(np.int32).tofile(f)
        G.dl.astype(np.int32).tofile(f)
        KB.astype(np.int32).tofile(f)
else:
    q = int(sys.argv[2])
    T = np.loadtxt(sys.argv[3], dtype=np.int64).reshape(q, q, q)
    np.save(sys.argv[4], T)
