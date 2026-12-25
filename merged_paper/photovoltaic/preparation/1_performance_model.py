"""Step 1, the four Alice Springs arrays: expected daily energy from a pvlib performance model.

Chain: measured global and diffuse irradiance, air temperature and wind -> solar position -> beam irradiance -> plane of the
array (Hay-Davies) -> incidence-angle loss (ASHRAE) -> cell temperature (Faiman) -> DC power (PVWatts) -> AC power (PVWatts
inverter). Two parameters are fitted: the effective DC rating and the temperature coefficient, on the odd ISO weeks of the
two calibration years in arrays.json. After that the model is never updated.

Usage: RAW_ALICE=/path/to/raw OUT=/path/to/work python3 1_performance_model.py AS11      (then AS13, AS14, AS33)
Output: $OUT/model_<array>.csv with e_meas and e_model (kWh per day) and valid (day usable)."""
import json, os, sys
import numpy as np, pandas as pd, pvlib
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__)); CFG = json.load(open(os.path.join(HERE, "arrays.json")))
KEY = sys.argv[1]; S = CFG[KEY]; L = CFG["location"]; TZ = L["tz"]; KW = S["nameplate_kw"]; CAL = S["calibration"]
OUT = os.environ.get("OUT", "work"); os.makedirs(OUT, exist_ok=True)

d = pd.read_csv(os.path.join(os.environ["RAW_ALICE"], S["raw"]), on_bad_lines="skip")
d["timestamp"] = pd.to_datetime(d["timestamp"], errors="coerce")
d = d.dropna(subset=["timestamp"]).drop_duplicates("timestamp").set_index("timestamp").sort_index()
d = d.rename(columns={"Active_Power": "p", "Global_Horizontal_Radiation": "ghi", "Diffuse_Horizontal_Radiation": "dhi",
                      "Weather_Temperature_Celsius": "tair", "Wind_Speed": "wind"})[["p", "ghi", "dhi", "tair", "wind"]].astype(float)
d.loc[(d.p < -0.2) | (d.p > 1.3 * KW), "p"] = np.nan                  # logger spikes
d.loc[(d.ghi < -10) | (d.ghi > 1600), "ghi"] = np.nan
d.loc[(d.dhi < -10) | (d.dhi > 900), "dhi"] = np.nan
d = d[d.index >= "2009-01-01"]
loc = pvlib.location.Location(L["lat"], L["lon"], TZ, L["alt"])

# shift of the time stamps that aligns measured with clear-sky irradiance best
cal = d.loc[CAL[0]:CAL[1]]; best = None
for shift in range(-15, 16, 5):
    cs = loc.get_clearsky(cal.index.tz_localize(TZ) + pd.Timedelta(minutes=shift), model="ineichen")["ghi"].values
    m = np.isfinite(cal.ghi.values) & (cs > 50); r = np.corrcoef(cal.ghi.values[m], cs[m])[0, 1]
    if best is None or r > best[1]: best = (shift, r)

sp = loc.get_solarposition(d.index.tz_localize(TZ) + pd.Timedelta(minutes=best[0]))
zen, azi = sp["apparent_zenith"].values, sp["azimuth"].values
extra = pvlib.irradiance.get_extra_radiation(d.index.tz_localize(TZ)).values; cosz = np.cos(np.radians(zen))
dni = np.clip(np.where(zen < 87, (d.ghi.values - d.dhi.values) / np.maximum(cosz, 0.05), 0.0), 0, 1.1 * extra)
tr = pvlib.irradiance.get_total_irradiance(S["tilt"], S["azimuth"], zen, azi, dni, d.ghi.values, d.dhi.values, dni_extra=extra, model="haydavies", albedo=0.25)
iam = pvlib.iam.ashrae(pvlib.irradiance.aoi(S["tilt"], S["azimuth"], zen, azi), b=0.05)
poa = np.asarray(tr["poa_global"]); poa_eff = np.asarray(tr["poa_direct"]) * iam + np.asarray(tr["poa_diffuse"])
clim = cal["wind"].groupby(cal.index.month).median()                  # wind is not measured after 2016: monthly median
wind = d.wind.fillna(pd.Series(d.index.month, index=d.index).map(clim)).values
tair = d.tair.interpolate(limit=6).values; p = d.p.values


def model(q, m=slice(None)):
    dc = pvlib.pvsystem.pvwatts_dc(poa_eff[m], pvlib.temperature.faiman(poa[m], tair[m], wind[m]), q[0], q[1])
    return np.clip(np.nan_to_num(pvlib.inverter.pvwatts(dc, pdc0=KW, eta_inv_nom=0.96)), 0, None)


odd = pd.DatetimeIndex(d.index).isocalendar().week.values % 2 == 1
use = (d.index >= CAL[0]) & (d.index <= CAL[1] + " 23:59") & odd & (zen < 75) & (poa > 150) & np.isfinite(p) & np.isfinite(tair)
q = np.array([KW, -0.0046])
for it in range(3):
    m = use.copy()
    if it: r = p / np.maximum(model(q), 1e-3); m &= (r > 0.6) & (r < 1.4)   # leave out outages and logger faults
    q = least_squares(lambda x: model(x, m) - p[m], q, bounds=([2.0, -0.008], [8.0, -0.001])).x

g = pd.DataFrame({"e_meas": d.p.fillna(0) * 5 / 60, "e_model": model(q) * 5 / 60,
                  "ok": (np.isfinite(d.p) & np.isfinite(d.ghi) & np.isfinite(d.dhi)).astype(int)}, index=d.index)
day = g.groupby(g.index.normalize()).agg(e_meas=("e_meas", "sum"), e_model=("e_model", "sum"), ok=("ok", "mean"))
day["valid"] = (day.ok >= 0.95) & (day.e_model > 2.0); day.index.name = "date"
day.drop(columns="ok").to_csv(os.path.join(OUT, f"model_{KEY}.csv"))
print(f"{KEY}: time shift {best[0]:+d} min, DC rating {q[0]:.3f} kW, temperature coefficient {100 * q[1]:.3f} %/K, {int(day.valid.sum())} valid days")
