"""Functions for the photovoltaic experiment: faults, scan and trend statistics, and the standard charts."""
import numpy as np
from numpy.lib.stride_tricks import sliding_window_view as swv
from sim_directed_scan import template
KAP = [1.25 * 1.26 ** i for i in range(12)]; J = 512; D = 365; STEP = 30
RAMPS = {"deg 2%/yr": 2 / 365.25, "deg 5%/yr": 5 / 365.25, "soil 0.05%/d": 0.05, "soil 0.1%/d": 0.1, "soil 0.2%/d": 0.2, "soil 0.5%/d": 0.5}
STEPS = {"step 3%": 3.0, "step 5%": 5.0, "step 10%": 10.0}
def families():
    return np.array([(j, kap) + template(j, kap) for kap in KAP for j in range(1, J + 1)])
def scan_stats(x, F, n):
    """row maxima for all times, and the matrix Z[e, f] for e >= n only (float32)"""
    T = len(x); idx = np.arange(T, dtype=float); S0 = np.r_[0, np.cumsum(x)]; S1 = np.r_[0, np.cumsum(x * idx)]
    e = np.arange(T); mx = np.full(T, -np.inf); Z = np.full((T - n, len(F)), -np.inf, dtype=np.float32)
    for f, (j, kap, a, c, nv) in enumerate(F):
        j = int(j); a = int(a); ok = (e + a >= 0) & (e - j >= 0); ee = e[ok]
        lo1, hi1, lo2 = ee + a, ee - j, ee - j + 1
        d1 = (S1[hi1 + 1] - S1[lo1]) + (-ee + j - c) * (S0[hi1 + 1] - S0[lo1])
        d2 = (1 - kap) * (S1[ee + 1] - S1[lo2]) + ((1 - kap) * (j - ee) - c) * (S0[ee + 1] - S0[lo2])
        z = (d1 + d2) / nv; mx[ee] = np.maximum(mx[ee], z); dep = ee >= n; Z[ee[dep] - n, f] = z[dep]
    return mx, Z
def responses(F):
    """unit ramp and unit step responses R[d, f], S[d, f], d = steps after the onset (fault acts from onset + 1)"""
    R = np.zeros((D + 1, len(F)), dtype=np.float32); S = np.zeros_like(R); d = np.arange(D + 1)
    for f, (j, kap, a, c, nv) in enumerate(F):
        j = int(j); a = int(a); p = np.arange(a, 1); q = p + j; v = np.where(q <= 0, q, (1 - kap) * q).astype(float) - c
        L = len(v); i = np.arange(L, dtype=float); Sv = np.r_[np.cumsum(v[::-1])[::-1], 0.0]; Siv = np.r_[np.cumsum((i * v)[::-1])[::-1], 0.0]
        qq = L - 1 - d; ok = qq >= 0; qv = qq[ok]
        R[ok, f] = -(Siv[qv] - qv * Sv[qv]) / nv; R[~ok, f] = -(Siv[0] - qq[~ok] * Sv[0]) / nv
        S[ok, f] = -Sv[qv + 1] / nv
    return R, S
def ewma_score(x, alpha=1 / 60, lag=7):
    R = np.empty(len(x)); R[0] = x[0]
    for t in range(1, len(x)): R[t] = R[t - 1] + alpha * (x[t] - R[t - 1])
    m7 = np.r_[np.full(lag - 1, np.nan), swv(x, lag).mean(1)]; ref = np.r_[np.full(lag, np.nan), R[:-lag]]
    return ref - m7
def cusum_runs(z, starts):
    """max-so-far CUSUM path for runs started at each index in starts (365 steps), baseline = median of previous 365 days"""
    out = np.zeros((len(starts), D + 1)); 
    for i, nu in enumerate(starts):
        mu0 = np.median(z[nu - 365:nu]); s = 0.0
        for d in range(D + 1): s = max(0.0, s + (mu0 - z[nu + d]) - 0.5); out[i, d] = s
    return out

H = 90
def slopes(y, seg, n):
    t = np.arange(H) - (H - 1) / 2; den = (t ** 2).sum(); out = []
    for s in np.unique(seg[:n]):
        idx = np.nonzero(seg[:n] == s)[0]
        if len(idx) < H: continue
        ys = y[idx]; out += [(ys[i:i + H] * t).sum() / den for i in range(0, len(ys) - H + 1)]
    return np.array(out)

LS = np.arange(10, 731, 5)
def trend_stats(x, n):
    """trend scan: (minus) standardised least-squares slope over the last L points, e >= n"""
    T = len(x); i = np.arange(T, dtype=float); S0 = np.r_[0, np.cumsum(x)]; S1 = np.r_[0, np.cumsum(x * i)]; e = np.arange(n, T); Z = np.full((T - n, len(LS)), -np.inf, np.float32)
    for f, L in enumerate(LS):
        ok = e - L + 1 >= 0; ee = e[ok]; c = ee - (L - 1) / 2; nv = np.sqrt(L * (L * L - 1.) / 12)
        Z[ok, f] = -((S1[ee + 1] - S1[ee + 1 - L]) - c * (S0[ee + 1] - S0[ee + 1 - L])) / nv
    return Z
def trend_resp():
    R = np.zeros((D + 1, len(LS)), np.float32); S = np.zeros_like(R)
    for f, L in enumerate(LS):
        p = np.arange(-L + 1, 1) + (L - 1) / 2; nv = np.sqrt(L * (L * L - 1.) / 12)
        for d in range(D + 1):
            t = np.arange(-L + 1, 1) + d; R[d, f] = (p @ np.clip(t, 0, None)) / nv; S[d, f] = (p @ (t > 0)) / nv
    return R, S
