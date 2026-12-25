"""Efficiency of the 12-shape grid (1.25 x 1.26^i) for fault speeds r/w, over lags 5 to 256 (Section VI-A)."""
import numpy as np


def template(j, k, n):
    u = np.arange(-n + 1, 1) + j; p = np.where(u <= 0, u, (1 - k) * u).astype(float)
    c = np.cumsum(p[::-1]) / np.arange(1, n + 1); i = int(np.flatnonzero(c >= c.max() - 1e-12)[-1])
    v = np.zeros(n); v[n - 1 - i:] = p[n - 1 - i:] - c[i]
    return p, v


GRID = [1.25 * 1.26 ** i for i in range(12)]; LAGS = (5, 10, 20, 40, 100, 256)
F = {j: [template(j, k, 11 * j + 20)[1] for k in GRID] for j in LAGS}


def eta(q):
    out = []
    for j in LAGS:
        p, v = template(j, q, 11 * j + 20)
        out.append(max(p @ g / np.linalg.norm(g) for g in F[j]) / np.linalg.norm(v))
    return min(out)


for q in (1.05, 1.1, 1.25, 1.5): print(f"r/w = {q}: efficiency {eta(q):.4f}, delay loss {100 * (eta(q) ** (-2 / 3) - 1):.1f} %")
s = np.geomspace(1.5, 10, 400); e = np.array([eta(q) for q in s]); print(f"smallest value for r/w in [1.5, 10]: {e.min():.4f} at r/w = {s[e.argmin()]:.2f}")
