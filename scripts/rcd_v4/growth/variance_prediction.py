# Spec 46.3: the leading pair term of var(Y) on orders sprinkled into a flat 4D diamond (|t| + r < 1, n points).
#   V2 = sum over related pairs of g(eps*mu)^2  ->  rho^(3/2) (1/8) sqrt(24/pi) c4 eps^(-1/2) I2,   for eps*n >> 1,
# with rho = 3n/(2 pi), c4 = int_0^inf x^(-1/2) g(x)^2 dx, g(x) = e^-x (1 - 9x + 8x^2 - 4x^3/3), and
# I2 = int over the diamond of int over directions of lambda_max^2, lambda_max = how far the future light ray from x in
# direction n stays inside. Derivation: pairs near the light cone; the hyperboloid of proper time tau inside the diamond
# has 3-volume (tau/2) * int dOmega lambda_max^2 for tau << lambda_max (non-compact boosts).
# Also checks the cancellation that keeps the MEAN finite: int x^(-1/2) g(x) dx = 0 exactly in 4D.
import numpy as np
from math import gamma, pi, sqrt
from scipy.integrate import quad
g = lambda x: np.exp(-x) * (1 - 9 * x + 8 * x**2 - 4 * x**3 / 3)
mean_int = gamma(.5) - 9 * gamma(1.5) + 8 * gamma(2.5) - 4 / 3 * gamma(3.5)
c4 = quad(lambda x: x**-.5 * g(x) ** 2, 0, np.inf, limit=200)[0]
for d in (2, 3, 5):   # the same mean integral in d dimensions: int x^(2/d - 1) g(x) dx (zero only for d = 4)
    a = 2 / d
    print(f"d = {d}: mean-cancellation integral {gamma(a) - 9 * gamma(a + 1) + 8 * gamma(a + 2) - 4 / 3 * gamma(a + 3):+.4f}")
print(f"d = 4: mean-cancellation integral {mean_int:+.2e} (exactly 0);  c4 = {c4:.5f}")
rng = np.random.default_rng(3); M = 4_000_000
x = rng.uniform(-1, 1, (3 * M, 4)); x = x[np.abs(x[:, 0]) + np.linalg.norm(x[:, 1:], axis=1) < 1]; M = len(x)
nh = rng.normal(size=(M, 3)); nh /= np.linalg.norm(nh, axis=1)[:, None]
t, xs = x[:, 0], x[:, 1:]
lam = ((1 - t) ** 2 - (xs**2).sum(1)) / (2 * ((1 - t) + (xs * nh).sum(1)))
I2 = (2 * pi / 3) * 4 * pi * np.mean(lam**2); err = (2 * pi / 3) * 4 * pi * np.std(lam**2) / sqrt(M)
print(f"I2 = {I2:.4f} +- {err:.4f}")
K = (1 / 8) * sqrt(24 / pi) * c4 * I2 * (3 / (2 * pi)) ** 1.5
print(f"prediction: V2 = {K:.4f} * n^1.5 * eps^-0.5")
for e in (1, .3, .1, .03, .01):
    print(f"  eps = {e:5}: " + "  ".join(f"n={n}: {K * n**1.5 * e**-.5:10.0f}" for n in (250, 1000, 8000)))
