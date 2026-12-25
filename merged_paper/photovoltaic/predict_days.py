"""Predicted against observed days for the ramp of 0.5 % per day (Section VIII-B, 1/99 scan, training thresholds).
Lag at which the mean of the scan reaches its threshold x: j = (3 x^2 sigma^2 / r_eff^2)^(1/3), with r_eff = r - sqrt(r a);
a = rho_- if the normal level is constant, a = w on the least favourable base."""
import numpy as np, pandas as pd
a = pd.read_csv("pv_arrays.csv").set_index("array"); d = pd.read_csv("pv_runs.csv.gz"); r = 0.5
d = d[(d.det == "scan 1/99") & (d.share == 0) & (d.fault == "soil 0.5%/d") & (d["first"] >= 0)]
for k, e in a.iterrows():
    fall, rise = e.rho_minus_pct_per_month / 30.44, e.rho_plus_pct_per_month / 30.44; g = d[d.stream == k]; x = g.thr.iloc[0]
    lag = lambda b: (3 * x ** 2 * e.noise_pct ** 2 / (r - np.sqrt(r * b)) ** 2) ** (1 / 3)
    share = 4.65 * e.noise_pct * np.sqrt(12 / 90 ** 3) / (fall + rise)     # 1st to 99th percentile of 90-day slopes of pure noise
    print(f"{k}: threshold {x:.1f}, constant level {lag(fall):.0f} days, least favourable base {lag(fall + rise):.0f} days, observed median {g['first'].median():.0f} days, noise share of the width {share:.2f}")
