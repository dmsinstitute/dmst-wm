# Summary of out/vs_d*_n*.txt (variance_scaling.py): spread of Y with a 90% bootstrap range, and how it compares with
# the single-pair estimates V2 (second-order term) and D (all single-pair terms), plus the growth exponent of the spread.
import glob, re, numpy as np
EPS = (1.0, 0.3, 0.1, 0.03, 0.01); rng = np.random.default_rng(0)
data = {}
for fn in glob.glob("out/vs_d*_n*.txt"):
    d, n = map(int, re.findall(r"d(\d+)_n(\d+)", fn)[0]); a = np.loadtxt(fn, ndmin=2)
    if len(a) >= 10: data[d, n] = a
for d in sorted({k[0] for k in data}):
    ns = sorted(n for dd, n in data if dd == d)
    print(f"d = {d}")
    for j, e in enumerate(EPS):
        rows, sds = [], []
        for n in ns:
            a = data[d, n]; Y = a[:, j]; sd = Y.std(ddof=1)
            bs = [rng.choice(Y, len(Y)).std(ddof=1) for _ in range(400)]
            lo, hi = np.percentile(bs, [5, 95]); V2 = a[:, 5 + j].mean(); D = a[:, 10 + j].mean(); sds.append(sd)
            rows.append(f"n={n}: sd {sd:8.0f} [{lo:.0f}-{hi:.0f}] sd/n^.75 {sd / n**.75:5.2f} var/V2 {sd**2 / V2:5.2f} var/D {sd**2 / D:5.2f} (S={len(Y)})")
        ex = [np.log(sds[i + 1] / sds[i]) / np.log(ns[i + 1] / ns[i]) for i in range(len(ns) - 1)]
        print(f"  eps = {e}:")
        for r in rows: print("    " + r)
        print("    local growth exponent of sd between successive n: " + ", ".join(f"{x:.2f}" for x in ex))
