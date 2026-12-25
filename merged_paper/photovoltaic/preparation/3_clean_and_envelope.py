"""Step 3, all streams: outage days, level jumps, noise level and drift envelope.

 1. Outage day: index outside 0.5 to 1.5 times the centred 31-day median, or below 0.6 times the centred 365-day median.
 2. Level jump: at each week boundary, the gap between a line fitted to the 8 weeks before and one fitted to the 8 weeks after.
    A jump is a gap above 3 % and above 5 standard errors, at least 8 weeks from a larger one. Jumps cut the record into segments.
 3. First 60 % of the valid days: long-run noise level (first-order autoregressive correction), and the envelope, the 1st and 99th
    percentiles of the least-squares slopes over 90-day windows that do not cross a jump.

Usage: OUT=/path/to/work DATA_DIR=/path/to/streams python3 3_clean_and_envelope.py
Output: clean_<stream>.csv.gz and envelope_by_stream.csv in DATA_DIR, the input of ../pv_experiment.py"""
import glob, json, os
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); CFG = json.load(open(os.path.join(HERE, "arrays.json")))
WORK = os.environ.get("OUT", "work"); OUT = os.environ.get("DATA_DIR", "data"); os.makedirs(OUT, exist_ok=True)
H = 90; TRAIN = 0.6; PM = 30.44 * 100                                 # slope per day -> % per month


def mad_sd(e):
    e = e[np.isfinite(e)]; return 1.4826 * np.median(np.abs(e - np.median(e)))


def window_slopes(y):
    """least-squares slope over every window of H days (missing days left out; at least H/2 days needed)"""
    t = np.arange(len(y), dtype=float); ok = np.isfinite(y).astype(float); yy = np.where(ok > 0, y, 0.0)
    C = [np.r_[0.0, np.cumsum(v)] for v in (ok, ok * t, ok * t * t, yy, yy * t)]; a = np.arange(0, max(1, len(y) - H + 1))
    n, St, Stt, Sy, Sty = [c[a + H] - c[a] for c in C]; den = n * Stt - St ** 2; g = (n >= H / 2) & (den > 0)
    return (n * Sty - St * Sy)[g] / den[g]


def jumps(lv, m=8):
    wk = lv.resample("W").agg(lambda v: np.nanmedian(v) if np.isfinite(v).sum() >= 4 else np.nan)
    z = wk.values; n = len(z); se = mad_sd(np.diff(z)) / np.sqrt(2) * np.sqrt(8 / m); gap = np.full(n, np.nan); t = np.arange(m, dtype=float)
    for k in range(m, n - m + 1):
        a, b = z[k - m:k], z[k:k + m]; fa, fb = np.isfinite(a), np.isfinite(b)
        if fa.sum() < m - 2 or fb.sum() < m - 2: continue
        gap[k] = np.polyval(np.polyfit(t[fb], b[fb], 1), -0.5) - np.polyval(np.polyfit(t[fa], a[fa], 1), m - 0.5)
    cand = np.where(np.isfinite(gap) & (np.abs(gap) > np.log(1.03)) & (np.abs(gap) / se > 5))[0]; out = []
    for k in sorted(cand, key=lambda k: -abs(gap[k])):
        if all(abs(k - j) >= m for j in out): out.append(k)
    return [wk.index[k] - pd.Timedelta(days=6) for k in sorted(out)]


def analyse(name, y):
    y = y.asfreq("D"); n = len(y)
    m31 = y.rolling(31, center=True, min_periods=11).median(); m365 = y.rolling(365, center=True, min_periods=60).median()
    outage = ((y < 0.5 * m31) | (y > 1.5 * m31) | (y < 0.6 * m365)).values; lv = np.log(y.where(~outage)); seg = np.zeros(n, int)
    for day in jumps(lv): seg[y.index >= day] += 1
    valid = np.where(np.isfinite(y.values))[0]; ntr = int(TRAIN * len(valid)); end = valid[ntr - 1] + 1; x = lv.values[:end]; st = seg[:end]
    e = x - pd.Series(x).rolling(31, center=True, min_periods=11).median().values; e = e[np.isfinite(e)]
    phi = float(np.clip(np.corrcoef(e[:-1], e[1:])[0, 1], 0, 0.95)); s = mad_sd(e) * np.sqrt((1 + phi) / (1 - phi)); sl = []
    for j in np.unique(st):
        i = np.where(st == j)[0]
        if len(i) >= H: sl.append(window_slopes(np.where(st == j, x, np.nan)[i[0]:i[-1] + 1]))
    sl = np.concatenate(sl)
    pd.DataFrame({"outage": outage, "log_level": lv, "segment": seg}, index=y.index).rename_axis("date").to_csv(os.path.join(OUT, f"clean_{name}.csv.gz"), float_format="%.6g")
    return dict(stream=name, train_days=ntr, noise_longrun_pct=100 * s, rho_minus_pct_per_month=max(0.0, -np.quantile(sl, 0.01)) * PM, rho_plus_pct_per_month=max(0.0, np.quantile(sl, 0.99)) * PM)


rows = []
for k in ("AS11", "AS13", "AS14", "AS33"):
    d = pd.read_csv(os.path.join(WORK, f"model_{k}.csv"), parse_dates=["date"]).set_index("date"); y = (d.e_meas / d.e_model).where(d.valid)
    rows.append(analyse(k, y[y.index >= CFG[k]["calibration"][0]]))
for f in sorted(glob.glob(os.path.join(WORK, "index_*.csv"))):
    d = pd.read_csv(f, parse_dates=["date"]).set_index("date"); y = d.perf_index.where((d.coverage >= 0.8) & ~d.bad_irradiance.astype(bool) & (d.perf_index > 0))
    if y.notna().sum() >= 400: rows.append(analyse(os.path.basename(f)[6:-4], y))
R = pd.DataFrame(rows); R.to_csv(os.path.join(OUT, "envelope_by_stream.csv"), index=False, float_format="%.4g"); print(R.round(3).to_string(index=False))
