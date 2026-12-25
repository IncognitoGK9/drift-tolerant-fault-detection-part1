# The merged paper: which script gives which result

> **Z. Ombiro, B. Shibwabo and A. M. Abdelmoniem, "How Slow Is Too Slow? The Price of Tolerating Drift in Sequential Fault Detection,"** manuscript prepared for *IEEE Transactions on Signal Processing*, 2026.

The paper merges the two earlier parts. This folder holds the experiments made for the merged version. Some results come from the older folders of this repository and of [part 2](https://github.com/IncognitoGK9/drift-tolerant-fault-detection-part2).

| Result in the paper | Script | Saved output |
|---|---|---|
| Fig. 2 (closest normal path) | `figures/make_fig_vtwin.py` | `figures/fig_vtwin_a.png`, `_b.png` |
| Fig. 3 (law and price) | `figures/make_fig_law.py ../../sim`; simulations: `../sim/run_rows23.py`, `../sim/sim_directed_scan.py` | `../sim/row2_final.json`, `../sim/directed_scan.csv` |
| Lemma 1 in 27 cases | `../sim/row1_final.py` | `../sim/row1.json` |
| False alarms, exact thresholds | `simulation/false_alarms.py` | `simulation/false_alarms_output.txt` |
| Efficiency of the 12-shape grid | `simulation/efficiency_range.py` | `simulation/efficiency_range_output.txt` |
| Table II, rows 1 to 4 | `simulation/run_detectors.py` | `simulation/detectors_results.json` |
| Table II, rows 5 to 7; ratios at higher thresholds | `simulation/run_further_detectors.sh` | `further_detectors_delay.txt`, `high_thresholds.txt` |
| Level jumps | part 2, `sim/sim_band_scan.py` | part 2, `sim/band_scan.csv` |
| Gated, frozen and ungated references | `simulation/references.py` | `simulation/references_output.txt` |
| Table III and supplementary photovoltaic tables | `photovoltaic/pv_experiment.py`, `summarise_pv.py` | `photovoltaic/pv_runs.csv.gz`, `pv_tables.txt` |
| Predicted and observed days | `photovoltaic/predict_days.py` | `photovoltaic/predict_days_output.txt` |

The settings are in `PROTOCOL.md`.

## Running

```bash
cd simulation && bash run_all.sh          # about 4 minutes with the saved noise runs; needs gcc
cd ../photovoltaic
python3 summarise_pv.py                   # tables from the saved runs, no raw data needed
python3 predict_days.py
DATA_DIR=/path/to/streams python3 pv_experiment.py    # full run, about 1 minute
```

With the saved noise runs, `run_all.sh` reproduces the saved outputs exactly. To repeat the noise runs as well, delete `simulation/noise_runs/` first; this takes much longer.

Columns of the saved delays: `further_detectors_delay.txt` has r/w, then mean delay (standard error) for the 7 slope windows, the 20 adaptive charts (weight by weight), the likelihood ratio and the trend scan. `high_thresholds.txt` has the threshold, r/w and w, then mean delay, standard error and share without alarm for the scan with known shape, the 12-shape scan, the trend scan, the two-block scan and the untuned adaptive chart.

## Input of `pv_experiment.py`
The streams are not redistributed here. `DATA_DIR` must hold:
- `clean_<stream>.csv.gz`, one row per day: `log_level` (log of the index, outage days empty), `outage` (True or False), `segment` (number of the stretch between level jumps);
- `envelope_by_stream.csv`, one row per stream: `stream`, `train_days` (60 % of the valid days), `noise_longrun_pct`, `rho_minus_pct_per_month`, `rho_plus_pct_per_month`. The values of the four arrays are in `photovoltaic/pv_arrays.csv`.

Index of the four arrays (AS11, AS13, AS14, AS33): measured daily energy over the daily energy from a pvlib chain with the site's measured irradiance, air temperature and wind. Index of the other streams: daily energy over plane-of-array insolation. Sources: DKA Solar Centre (https://dkasolarcentre.com.au) and NREL PVDAQ, system 2107 (https://openei.org/wiki/PVDAQ).
