#!/bin/bash
# All simulations of the merged paper that are not in ../../sim or in the part 2 repository.
# The noise runs (long) are saved in noise_runs/; delete that folder to repeat them.
set -e
gcc -O3 -march=native -ffast-math -o detectors detectors.c -lm
gcc -O3 -march=native -ffast-math -o further further_detectors.c -lm
if [ ! -d noise_runs ]; then
  mkdir noise_runs
  (./detectors null 1000 11 c g 0; ./detectors null 1000 12 c g 0) > noise_runs/null_const.txt        # worst normal path
  for q in 1.1 1.25 1.5; do ./detectors null 2000 21 c g 0 $q > noise_runs/o$q.txt; done              # shape known
  for q in 2 4 10; do ./detectors null 2000 22 c g 0 $q > noise_runs/o$q.txt; done
  ./detectors null 2000 31 r g 0.0502 > noise_runs/n_rg.txt                                           # rising at w
  ./detectors null 2000 31 s g 0.0502 > noise_runs/n_sg.txt                                           # switching speeds
  ./detectors null 2000 32 c u 0 > noise_runs/n_cu.txt                                                # uniform noise
  ./detectors null 2000 32 c t 0 > noise_runs/n_ct.txt                                                # t noise, 5 df
  ./detectors null 2000 32 c r 0 > noise_runs/n_cr.txt                                                # autoregressive, not corrected
  ./detectors null 2000 34 c rs 0 > noise_runs/n_crs.txt                                              # autoregressive, long-run variance
fi
python3 efficiency_range.py > efficiency_range_output.txt
python3 false_alarms.py > false_alarms_output.txt
python3 run_detectors.py
bash run_further_detectors.sh
(python3 references.py 2; python3 references.py 4) > references_output.txt
