import os
"""Drivers for the 4D test. plain: python3 drv.py plain k0 delta target T sweeps out
alt: python3 drv.py alt nf target T start_k0 start_delta plain_sweeps det_sweeps out  (field run started from another phase)"""
import sys, pickle, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from cdt4 import CDT4
mode = sys.argv[1]
if mode == "plain":
    k0, dl, tg, T, sw, out = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
    c = CDT4(T, k0=k0, delta=dl, k4=0.5, target=tg, epsv=0.01, seed=11)
    c.tune(max(1, sw // 40))
    rows = []
    for i in range(sw):
        c.sweep()
        c.k4 += 0.02 * 2 * c.epsv * (len(c.tops) - tg)
        if i % 5 == 0:
            rows.append((c.n0, c.n41, c.n32, 0.0, c.k4, *c.profile()))
    pickle.dump((0.0, tg, T, None, None, rows), open(out, "wb"))
    print("plain", k0, dl, "done", c.acc, flush=True)
if mode == "alt":
    nf, tg, T, sk0, sdl, ps, ds, out = float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]), int(sys.argv[7]), int(sys.argv[8]), sys.argv[9]
    A0, A41, A32 = 4.691, 5.343, 5.230
    c = CDT4(T, k0=sk0, delta=sdl, k4=0.5, target=tg, epsv=0.01, seed=77)
    c.tune(max(1, ps // 20))
    print("start", c.counts(), c.profile(), flush=True)
    c.k0, c.delta, c.k4, c.nf, c.approx = 0.0, 0.0, 1.45 - nf * (A32 - 2 * A41), nf, (A0, A41, A32)
    c.det_init()
    t0, rows, a0 = time.time(), [], sum(c.acc)
    for i in range(ds):
        c.sweep()
        c.k4 += 0.02 * 2 * c.epsv * (len(c.tops) - tg)
        n3 = c.profile()
        rows.append((c.n0, c.n41, c.n32, c.lnW, c.k4, *n3))
        if i % 50 == 49:
            pickle.dump((nf, tg, T, None, None, rows), open(out, "wb"))
            x = np.array(rows[-50:]); n4 = x[:, 1] + x[:, 2]
            print(f"sweep {i+1} N4 {n4.mean():.0f} N0/N4 {(x[:,0]/n4).mean():.4f} N4/N41 {(n4/x[:,1]).mean():.3f} k4 {c.k4:.3f} accepted {sum(c.acc)-a0} fails {getattr(c,'fails',0)} {time.time()-t0:.0f}s profile {n3}", flush=True)
    c.check(); print("structure ok; tracked ln W error", abs(c.refresh()))
