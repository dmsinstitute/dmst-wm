# Summary table for spec 43: sum43 runs (exact-row guided population sampler).
# usage: summarize43.py RUNPREFIX N [RUNPREFIX N ...]   (prefix without extension)
# Prints, per run: averages over the last 50 sweeps of the series, present geometry (geom.py) and
# 4D history spectral dimension (analyze.py), in one line each.
import sys, subprocess, numpy as np, os
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import geom, analyze

def series(pre, last=50):
    a = np.loadtxt(pre + ".series")[-last:]
    return dict(N3=a[:, 1].mean(), n0=(a[:, 2] / a[:, 1]).mean(), maxdeg=a[:, 3].mean(), n4=a[:, 4].mean(),
                growth=a[:, 8].mean(), growth_err=a[:, 8].std() / np.sqrt(len(a) / 5), ess=a[:, 10].mean())

args = sys.argv[1:]
for pre, N in zip(args[::2], args[1::2]):
    N = int(N); s = series(pre)
    ps = geom.load(pre + ".presents")
    r = [geom.stats(x[2]) for x in ps]; md = np.mean([x[0] for x in r]); vol = np.mean([x[2] for x in r], 0)
    bex = np.log(vol[6] / vol[3]) / np.log(2)
    h = analyze.history(pre + ".history", N)
    ds = " ".join(f"{v:.2f}" for k, v in sorted(h["ds"].items()))
    print(f"{os.path.basename(pre):24s} N3 {s['N3']:6.1f} N0/N3 {s['n0']:.3f} maxdeg {s['maxdeg']:5.1f} growth {s['growth']:.4f}+-{s['growth_err']:.4f} "
          f"| present: mean dist {md:.2f} ball exp 3->6 {bex:.2f} | history ({h['L']} cells) ds 10-20..160-320: {ds}", flush=True)
