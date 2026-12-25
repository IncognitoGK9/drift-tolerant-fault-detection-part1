# Protocol of the experiments in the merged paper

Model for the simulations: the model of the paper, noise level 1, false-alarm level gamma = 10^4, horizon 2 gamma = 20,000 steps.

## 1. Detectors at equal false-alarm probability (Table II, `simulation/`)
- Every detector is a statistic in cone coordinates. Its largest false-alarm probability is on the path that is constant there, so each threshold is the median of the largest value over 20,000 steps in 2,000 runs of pure noise.
- Fault: on the least favourable base; r/w = 1.1, 1.25, 1.5, 2, 4, 10; w is set so that k* = 40 steps; 1,024 steps of history; 4,000 runs per point.
- Detectors: the scan with known shape and with 12 shapes (lags 1 to 256); the trend scan (windows 3 to 512); the two-block scan (blocks 1 to 256); the squared distance of the last 200 points from their best nondecreasing fit; one slope window (30, 40, 50, 60, 70, 80 or 100 points); an adaptive chart (weight 1/20, 1/30, 1/40, 1/60 or 1/100; mean of the last 7, 15, 25 or 35 points). For the last two, the setting that is best at r = 2w is reported.
- The settings of the last three detectors were chosen after an independent check had shown that the first adaptive chart (weight 1/20, 7 points) was badly tuned. Its results are kept in `detectors_results.json`.
- `high_thresholds.txt`: the same detectors at common thresholds 4.67, 6.1, 8, 12 and 16 (2,000 runs).

## 2. False alarms (Section VIII-A)
The 12-shape scan on 2,000 runs each of: constant path; path rising at w = 0.0502; path switching between the extreme speeds every 40 steps on average; uniform noise; t noise with 5 degrees of freedom; autoregressive noise (0.3) with and without the long-run variance.

## 3. References that follow the data (supplementary table)
Tracker gain 0.1; speed caps 0.5, 0.1 and 0.05; alarm level 4.69; gate level = 99 % quantile of the scan on pure noise; 1,000 runs. Compared: gated, frozen at the alarm, not gated. The paper shows caps 0.5 and 0.05.

## 4. Photovoltaic streams (Table III and supplementary tables, `photovoltaic/`)
- Streams: four arrays in Alice Springs (measured energy divided by the energy that a pvlib model predicts from the weather) and 23 further streams on energy over insolation. Outage days are removed. A day on which the index is below half of its expected value also counts as an outage.
- First 60 % of each stream: long-run noise level, envelope (1st and 99th percentiles of 90-day slopes; narrower envelope: 10th and 90th), thresholds. Then frozen.
- Last 40 %: runs of 365 days with onsets every 30 valid days. Faults: ramps of 2 and 5 % per year and 0.05, 0.1, 0.2 and 0.5 % per day; steps of 3, 5 and 10 %; no fault; and a ramp of 0.01 % per year as a check (it must not change the alarm share, and it does not).
- Thresholds: (a) the largest value in the training period; (b) the 90 % quantile of the largest values of those no-fault runs of the same stream that do not overlap the tested run.
- Fixed after a first look at the data: the narrower envelope, the outage rule at half of the expected value (one array, AS33, has almost a year of dead output in the test period), and threshold (b). An earlier version of (b) used all no-fault runs of the stream. Overlapping runs share their largest value, so any fault, however small, then set off a whole group of runs. That version is not used.
