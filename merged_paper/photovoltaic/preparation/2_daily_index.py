"""Step 2, the further streams (3 arrays at Yulara, inverters of PVDAQ system 2107): daily energy over plane-of-array
insolation, without a performance model.

The power column of inverter 15 of system 2107 has a different name in the source file ("ac_power_iinv"); both names are read.

Usage: RAW_YULARA=/path/to/raw RAW_PVDAQ=/path/to/raw OUT=/path/to/work python3 2_daily_index.py
Output: $OUT/index_<stream>.csv with coverage, bad_irradiance and perf_index, one row per day."""
import os
import numpy as np, pandas as pd

OUT = os.environ.get("OUT", "work"); os.makedirs(OUT, exist_ok=True)
YULARA = {"YU1": "5-Site_DG-PV1-DB-DG-M1A.csv", "YU2": "10-Site_SS-PV1-DB-SS-1A.csv", "YU4": "11-Site_LD-PV1-DB-LD-1A.csv"}
RATING = {"YU1": 1058.4, "YU2": 226.8, "YU4": 327.6}                                 # kW, only used to drop faulty readings


def daily(power, irr, kw, name):
    h = 5 / 60; g = pd.DataFrame({"e": power.clip(lower=0) * h, "i": irr.clip(lower=0) * h / 1000, "v": power.notna() & irr.notna()}); by = g.groupby(g.index.normalize())
    t = pd.DataFrame({"e": by["e"].sum(min_count=1), "i": by["i"].sum(min_count=1), "coverage": by["v"].mean()})
    t["bad_irradiance"] = t.i > 10.0; t["perf_index"] = t.e / (t.i * kw)
    t.loc[(t.i < 0.5) | t.bad_irradiance | (t.coverage < 0.8), "perf_index"] = np.nan
    t.index.name = "date"; t[["coverage", "bad_irradiance", "perf_index"]].to_csv(os.path.join(OUT, f"index_{name}.csv")); print(name, int(t.perf_index.notna().sum()), "days with an index")


for name, f in YULARA.items():
    d = pd.read_csv(os.path.join(os.environ["RAW_YULARA"], f), low_memory=False, on_bad_lines="skip")
    d["timestamp"] = pd.to_datetime(d["timestamp"], errors="coerce")
    d = d.dropna(subset=["timestamp"]).drop_duplicates("timestamp").set_index("timestamp").sort_index()
    d = d.apply(pd.to_numeric, errors="coerce").astype("float32"); d = d.mask(d.abs() > 9.0e4)      # 99999.9 marks a missing value
    d = d.reindex(pd.date_range(d.index.min().floor("5min"), d.index.max().ceil("5min"), freq="5min"))
    p = d["Active_Power"]; p = p.where(p > -0.05 * RATING[name])
    irr = {c: d[c].where((d[c] > -20) & (d[c] < 1600)) for c in ("Radiation_Global_Tilted", "Pyranometer_1", "Global_Horizontal_Radiation") if c in d}
    e = p.clip(lower=0).groupby(p.index.normalize()).sum(); live = e[e > 0.05 * e.quantile(0.95)]
    span = slice(live.index.min(), live.index.max() + pd.Timedelta("23h55min")); p = p.loc[span]; irr = {c: v.loc[span] for c, v in irr.items()}
    cov = {c: v.notna().mean() for c, v in irr.items()}                                              # tilted sensor first, if it covers half the time
    c = max(cov, key=lambda k: (cov[k] > 0.5, k == "Radiation_Global_Tilted", k == "Pyranometer_1", cov[k])); g = irr[c]; sun = g > 600
    kw = float(p[sun].quantile(0.995) / (g[sun].quantile(0.995) / 1000.0))
    daily(p, g, kw, name)

R = os.environ["RAW_PVDAQ"]
irr = pd.read_csv(os.path.join(R, "2107_irradiance_data.csv"), parse_dates=["measured_on"]).set_index("measured_on"); irr.columns = ["g"]
el = pd.read_csv(os.path.join(R, "2107_electrical_data.csv"), parse_dates=["measured_on"], low_memory=False, on_bad_lines="skip",
                 usecols=lambda c: c == "measured_on" or "_ac_power_" in c)
el = el.drop_duplicates("measured_on").set_index("measured_on").sort_index().apply(pd.to_numeric, errors="coerce").astype("float32")
grid = pd.date_range(el.index.min().floor("5min"), el.index.max().ceil("5min"), freq="5min"); el = el.reindex(grid)
g = irr[~irr.index.duplicated()].reindex(grid)["g"]; g = g.where((g > -20) & (g < 1600))
for c in sorted(c for c in el if c.startswith("inv_")):
    p = el[c].where(el[c] > -0.5); daily(p, g, float(np.nanquantile(p.values, 0.995)), "PVDAQ" + c.split("_")[1])
