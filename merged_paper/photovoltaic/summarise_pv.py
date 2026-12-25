"""Tables of the photovoltaic experiment from the saved runs (no raw data needed).
Usage: python3 summarise_pv.py > pv_tables.txt"""
import pandas as pd
d = pd.read_csv("pv_runs.csv.gz"); d["hit"] = d["first"] >= 0
F = ["none", "tiny 0.01%/yr", "deg 2%/yr", "deg 5%/yr", "soil 0.05%/d", "soil 0.1%/d", "soil 0.2%/d", "soil 0.5%/d", "step 5%", "step 10%"]
C = ["scan 1/99", "scan 10/90", "trend 10/90", "cusum", "adaptive", "yoy"]


def share(g):
    return g.groupby(["det", "fault", "stream"]).hit.mean().groupby(["det", "fault"])


def med(g):
    return g[g.hit].groupby(["det", "fault"])["first"].median()


main = d[(d.group == "pvlib") & (d.share == .1)]
print("Main table: four arrays, thresholds from no-fault runs that do not overlap the tested run (target 10 %)")
print(share(main).mean().unstack("det").loc[F, C].round(2).to_string())
print("median delay, 0.5 %/day:", med(main).unstack("det").loc["soil 0.5%/d", C].to_dict())
print("runs per fault:", main[(main.det == "yoy") & (main.fault == "none")].groupby("stream").size().to_dict())
tr = d[(d.group == "pvlib") & (d.share == 0)]; s = share(tr)
print("\nSupplementary table, four arrays, thresholds from the training period: share (min-max over arrays) / median delay")
m, lo, hi, md = s.mean(), s.min(), s.max(), med(tr)
for f in F:
    print(f"{f:14s}", *[f"{m[c, f]:.2f} ({lo[c, f]:.2f}-{hi[c, f]:.2f})/{md.get((c, f), float('nan')):.0f}".rjust(22) for c in C])
print("\nSupplementary table, 23 further streams, thresholds from the training period")
print(share(d[(d.group == "index") & (d.share == 0)]).mean().unstack("det").loc[F, C].round(2).to_string())
