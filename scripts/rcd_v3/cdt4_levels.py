import os
"""Per-level field weights: ln det'(d_k* d_k) for k = 0..3, regressed on N0, N41, N32."""
import sys, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from cdt4 import CDT4
from dirac_checks import levels_from_tops, coboundaries
seed = int(sys.argv[1]); data = []
pts = [(0, 0), (2.2, 0.6), (5, 0.6), (2.2, -0.1), (1, 0.3), (3.5, 0.2), (4, 0), (0, 0.6), (6, 0.3)]
for k0, dl in pts[seed::3]:
    for tg in (300, 500, 700):
        c = CDT4(6, k0=k0, delta=dl, k4=0.5, target=tg, epsv=0.005, seed=3 + seed)
        c.tune(15)
        for rep in range(2):
            c.sweep(100)
            lv = []
            for d in coboundaries(levels_from_tops(c.tops)):
                s = np.linalg.svd(d, compute_uv=False)
                lv.append(2 * np.log(s[s > 1e-9 * s[0]]).sum())
            data.append((c.n0, c.n41, c.n32, *lv))
            print(k0, dl, tg, data[-1], flush=True)
pickle.dump(np.array(data), open(f"lev{seed}.pkl", "wb"))
