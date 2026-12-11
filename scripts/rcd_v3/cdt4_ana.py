import sys, pickle, glob, numpy as np
for f in sorted(glob.glob(sys.argv[1] + "/*.pkl")):
    try: nf, tg, T, r, P, rows = pickle.load(open(f, "rb"))
    except Exception as e: continue
    x = np.array(rows, float)
    if len(x) < 20: continue
    def stats(x):
        n4 = x[:, 1] + x[:, 2]; pr = x[:, 5:]
        nb = np.mean([np.corrcoef(p[:-1], p[1:])[0, 1] for p in pr])
        return (x[:, 0] / n4).mean(), (n4 / x[:, 1]).mean(), (pr.max(1) / pr.sum(1)).mean(), nb, (pr <= 8).sum(1).mean()
    h = len(x) // 2
    a, b = stats(x[h // 2:h] if h > 40 else x[:h]), stats(x[h:])
    print(f"{f.split('/')[-1]:24s} n={len(x):5d}  2nd quarter: N0/N4 {a[0]:.4f} N4/N41 {a[1]:.3f} max {a[2]:.2f} nbr {a[3]:+.2f} tiny {a[4]:.1f} | last half: N0/N4 {b[0]:.4f} N4/N41 {b[1]:.3f} max {b[2]:.2f} nbr {b[3]:+.2f} tiny {b[4]:.1f}")
