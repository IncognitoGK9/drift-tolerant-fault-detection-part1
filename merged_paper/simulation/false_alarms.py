"""False alarms of the 12-shape scan and exact thresholds (Section VIII-A). Each row of noise_runs/n_*.txt holds the largest values,
over 2 gamma = 20,000 steps, of: the 12-shape scan, the trend scan, the two-block scan, the untuned adaptive chart."""
import numpy as np
L = lambda f: np.loadtxt(f"noise_runs/{f}.txt")
formula = np.sqrt(2 * np.log(4 * 1e4 * 256 * 12)); exact = np.median(L("null_const"), 0)
print("formula threshold %.2f; exact thresholds" % formula, exact.round(2))
print("shape known, exact thresholds", {q: round(float(np.median(L(f"o{q}"))), 2) for q in ("1.1", "1.25", "1.5", "2", "4", "10")})
for f, name in (("null_const", "constant in cone coordinates (worst path)"), ("n_rg", "rising at w"), ("n_sg", "switching speeds"), ("n_cu", "uniform noise"),
                ("n_ct", "t noise, 5 degrees of freedom"), ("n_cr", "autoregressive 0.3, no correction"), ("n_crs", "autoregressive 0.3, long-run variance")):
    a = L(f)[:, 0]; print(f"{name:42s} share of runs with an alarm: exact threshold {(a > exact[0]).mean():.3f}, formula threshold {(a > formula).mean():.4f}")
