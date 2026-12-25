"""Figure 2 of the merged paper: the least favourable normal path (the V twin) for r = 4w, from the exact quadratic
program (same program and parameters as ../../sim/make_fig_vtwin.py), saved as two single-column panels.
Deterministic. Usage: python3 make_fig_vtwin.py  ->  fig_vtwin_a.png, fig_vtwin_b.png"""
import numpy as np
from scipy.optimize import lsq_linear
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "legend.fontsize": 7.5, "xtick.labelsize": 8.5, "ytick.labelsize": 8.5, "font.family": "serif", "mathtext.fontset": "cm"})
RHO_M, RHO_P, Q, K = 0.5, 0.5, 4.0, 30
W = RHO_M + RHO_P; R = Q * W; M = R - W; REFF = R - np.sqrt(R * W); C = K * W * (np.sqrt(Q) - 1.0); EXTRA = 8
def qp_paths(k, r, rho_m, rho_p, extra):
    w = rho_m + rho_p; N = int(np.ceil(k * (np.sqrt(r / w) - 1))) + extra
    ts = np.arange(-N, k + 1); n = len(ts); L = np.tril(np.ones((n, n))); A = np.hstack([L, -L]); rhs = -r * np.clip(ts, 0, None)
    res = lsq_linear(A, rhs, bounds=(np.full(2 * n, -rho_m), np.full(2 * n, rho_p)), method="bvls", tol=1e-12, max_iter=5000)
    x = L @ res.x[:n]; b = L @ res.x[n:]; return ts, x, b, b - r * np.clip(ts, 0, None)
ts, x, b, f = qp_paths(K, R, RHO_M, RHO_P, EXTRA); d = x - f
print(f"E(k) [QP] = {(d**2).sum():.3f}, (1/3) r_eff^2 k^3 = {REFF**2*K**3/3:.3f}, delta(k) = {d[-1]:.3f} (k r_eff = {K*REFF:.3f})")
fig, a = plt.subplots(figsize=(3.5, 1.5), dpi=400)
a.plot(ts, b, "--", color="0.5", lw=1.4, label=r"base $b$ (rises at $\rho_+$)")
a.plot(ts, f, color="#d62728", lw=1.8, label=r"faulty path $f=b-r(t)_+$")
a.plot(ts, x, color="#1f77b4", lw=1.8, label=r"normal twin $x$ (falls at $\rho_-$)")
for t0 in (-C / W, K): a.axvline(t0, color="k", ls=":", lw=0.7)
a.axvline(0, color="k", lw=0.7); a.set_xlabel(r"time $t$ (onset at 0)"); a.set_ylabel("mean level"); a.text(-1.5, 26, r"base $b$, rises at $\rho_+$", color="0.35", ha="right"); a.text(1.5, -80, r"faulty path $f$", color="#d62728", ha="left"); a.text(-1.5, -45, r"twin $x$, falls at $\rho_-$", color="#1f77b4", ha="right"); a.set_ylim(-95, 48)
fig.tight_layout(pad=0.3); fig.savefig("fig_vtwin_a.png"); plt.close(fig)
fig, bx = plt.subplots(figsize=(3.5, 1.5), dpi=400)
bx.plot(ts, d, color="k", lw=1.8); bx.axhline(0, color="0.6", lw=0.6); bx.axvline(0, color="k", lw=0.7)
for t0 in (-C / W, K): bx.axvline(t0, color="k", ls=":", lw=0.7)
bx.annotate(r"$\delta(k)=k\,r_{\mathrm{eff}}$", xy=(K, d[-1]), xytext=(K - 14, d[-1]), arrowprops=dict(arrowstyle="->", lw=0.7), va="center", ha="right")
bx.text(-3, 0.6 * d[-1], r"slope $m=r-w$", ha="right"); bx.text(-28, -30, r"slope $-w$")
bx.set_xlabel(r"time $t$ (onset at 0)"); bx.set_ylabel(r"gap $\delta=x-f$")
bx.set_ylim(-40, 70); fig.tight_layout(pad=0.3); fig.savefig("fig_vtwin_b.png"); plt.close(fig)
