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
| Daily input of `pv_experiment.py` | `photovoltaic/preparation/`, steps 1 to 3 | not redistributed (see below) |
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

## Preparing the solar data

The raw data belong to their providers and are not copied here. They are free to download: DKA Solar Centre (https://dkasolarcentre.com.au) for the four arrays in Alice Springs and the three at Yulara, and NREL PVDAQ, system 2107 (https://openei.org/wiki/PVDAQ). The file names and MD5 sums of the versions used are in `photovoltaic/preparation/RAW_DATA_MD5.txt`. The providers may since have added data to their files.

```bash
pip install pvlib
cd photovoltaic/preparation
export OUT=/path/to/work DATA_DIR=/path/to/streams
for a in AS11 AS13 AS14 AS33; do RAW_ALICE=/path/to/alice python3 1_performance_model.py $a; done
RAW_YULARA=/path/to/yulara RAW_PVDAQ=/path/to/pvdaq python3 2_daily_index.py
python3 3_clean_and_envelope.py
cd .. && python3 pv_experiment.py
```

| Step | What it does |
|---|---|
| 1 | Four arrays in Alice Springs: measured daily energy and the energy that a pvlib model predicts from the weather |
| 2 | Further streams: daily energy over plane-of-array insolation |
| 3 | All streams: index, outage days, level jumps, noise level and envelope |

From the raw files listed, these steps and `pv_experiment.py` give the same alarm days, tables and predicted days as the saved outputs (checked with pvlib 0.16.2, pandas 3.1.2 for steps 1 and 3, pandas 2.3.3 for step 2).

**Which streams are used.** Step 3 gives 30 streams: the 4 arrays in Alice Springs and 26 further ones. In three inverters (02, 06, 07) no run of 365 days fits after the training period, so the paper reports 23 further streams. Inverter 15 is not used, because its power column has a different name in the source file. With it, the average alarm shares of the further streams (training thresholds) change by at most 0.03.

**Files read by `pv_experiment.py`** (folder `DATA_DIR`):
- `clean_<stream>.csv.gz`, one row per day: `outage` (True or False), `log_level` (log of the index, outage days empty), `segment` (number of the stretch between level jumps);
- `envelope_by_stream.csv`, one row per stream: `stream`, `train_days` (60 % of the valid days), `noise_longrun_pct`, `rho_minus_pct_per_month`, `rho_plus_pct_per_month`. The values of the four arrays are also in `photovoltaic/pv_arrays.csv`.
