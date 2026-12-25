"""Faults in physical units on photovoltaic streams (Section VIII-B and the supplementary tables). Protocol: ../PROTOCOL.md, section 4.
Input folder DATA_DIR: envelope_by_stream.csv and one clean_<stream>.csv.gz per stream (made by preparation/).
share = 0: threshold = largest training value; share = s > 0: threshold = (1 - s) quantile of the largest values of the
no-fault runs of the same stream that do not overlap the tested run.
Usage: DATA_DIR=/path/to/streams python3 pv_experiment.py   ->  pv_runs.csv.gz"""
import glob, os, time
import numpy as np, pandas as pd
from pv_common import D, STEP, RAMPS, STEPS, families, scan_stats, responses, ewma_score, cusum_runs, slopes, trend_stats, trend_resp, swv
ENV = os.environ.get("DATA_DIR", "data"); SHARES = (0, .01, .02, .05, .1, .15, .2, .3, .4)
F = families(); RS = responses(F); TR = trend_resp(); dd = np.arange(D + 1)
faults = [("none", "none", 0.), ("tiny 0.01%/yr", "ramp", .01 / 365.25)] + [(k, "ramp", v) for k, v in RAMPS.items()] + [(k, "step", v) for k, v in STEPS.items()]
env = pd.read_csv(ENV + "/envelope_by_stream.csv").set_index("stream"); rows = []; t0 = time.time()
ramp_g = np.r_[np.zeros(60), -np.arange(D + 1, dtype=float)]; step_g = np.r_[np.zeros(60), 0., -np.ones(D)]; ER, ES = ewma_score(ramp_g)[60:], ewma_score(step_g)[60:]
for f in sorted(glob.glob(ENV + "/clean_*.csv.gz")):
    name = os.path.basename(f)[6:-7]; d = pd.read_csv(f); ok = (~d.outage.astype(bool)) & d.log_level.notna(); y = 100 * d.log_level[ok].values.astype(float); seg = d.segment[ok].values
    e = env.loc[name]; s = float(e.noise_longrun_pct); live = y > -69.3; n = int(live[:int(e.train_days)].sum()); removed = (int((~live)[:int(e.train_days)].sum()), int((~live)[int(e.train_days):].sum())); y, seg = y[live], seg[live]; z = y / s; T = len(z); t = np.arange(T); on = np.arange(n + 1, T - D - 1, STEP)
    if len(on) == 0: continue
    sl = slopes(y, seg, n); r99 = float(e.rho_minus_pct_per_month) / 30.44 / s; r90 = max(0., -np.quantile(sl, .10)) / s
    X0 = {}; fin = lambda a: float(np.nanmax(a[np.isfinite(a)]))
    P = {}                                           # detector -> array [run, fault, d]
    for nm, rm in (("scan 1/99", r99), ("scan 10/90", r90)):
        mx, Z = scan_stats(z + rm * t, F, n); X0[nm] = fin(mx[600:n]); P[nm] = np.array([[(Z[nu - n:nu - n + D + 1] + (0 if k == "none" else v / s * (RS[0] if k == "ramp" else RS[1]))).max(1) for _, k, v in faults] for nu in on])
    for nm, rm in (("trend 1/99", r99), ("trend 10/90", r90)):
        X0[nm] = fin(trend_stats(z + rm * t, 600)[:n - 600].max(1)); Z = trend_stats(z + rm * t, n); P[nm] = np.array([[(Z[nu - n:nu - n + D + 1] + (0 if k == "none" else v / s * (TR[0] if k == "ramp" else TR[1]))).max(1) for _, k, v in faults] for nu in on])
    ew = ewma_score(z); med30 = np.r_[np.full(29, np.nan), np.median(swv(z, 30), 1)]; A = np.zeros((len(on), len(faults), D + 1)); C = A.copy(); Y = A.copy()
    for i, nu in enumerate(on):
        mu0 = np.median(z[nu - 365:nu]); ref = med30[nu - 365:nu + 1]
        for g, (_, k, v) in enumerate(faults):
            v = v / s; A[i, g] = ew[nu:nu + D + 1] + (0 if k == "none" else v * (ER if k == "ramp" else ES))
            zi = z[nu:nu + D + 1] + (0 if k == "none" else (-v * dd if k == "ramp" else np.r_[0., -v * np.ones(D)])); c = 0.
            for q in range(D + 1): c = max(0., c + mu0 - zi[q] - .5); C[i, g, q] = c
            Y[i, g] = ref - np.median(swv(np.r_[z[nu - 29:nu], zi], 30), 1)
    X0["adaptive"] = fin(ew[100:n]); yy = np.r_[np.full(365, np.nan), med30[:-365] - med30[365:]]; X0["yoy"] = fin(yy[400:n]); X0["cusum"] = float(cusum_runs(z, np.arange(366, n - D - 1, STEP)).max())
    P["cusum"] = C; P["adaptive"] = A; P["yoy"] = Y
    far = np.abs(on[:, None] - on[None, :]) > D + 90              # no-fault runs that do not overlap run i
    for nm, X in P.items():
        m0 = X.max(2)[:, 0]
        for share in SHARES:
            if share == 0: x = np.full(len(on), X0[nm])           # largest training value
            else: x = np.array([np.quantile(m0[far[i]], 1 - share) if far[i].any() else np.nan for i in range(len(on))])
            hit = X > x[:, None, None]; first = np.where(hit.any(2), hit.argmax(2), -1)
            for i, nu in enumerate(on):
                if np.isfinite(x[i]):
                    for g, (fn, _, _) in enumerate(faults):
                        rows.append((name, "pvlib" if name.startswith("AS") else "index", nm, share, int(nu), fn, int(first[i, g]), round(float(x[i]), 3)))
    print(name, len(on), "outage days removed (train, deploy)", removed, {k: round(v, 1) for k, v in X0.items()}, f"[{time.time()-t0:.0f}s]", flush=True)
pd.DataFrame(rows, columns="stream group det share onset fault first thr".split()).to_csv("pv_runs.csv.gz", index=False)
