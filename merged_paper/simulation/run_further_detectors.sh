#!/bin/bash
# Further detectors of Table II, and the detectors at higher common thresholds.
set -e
if [ ! -f noise_runs/further_detectors_noise.txt ]; then (./further null 1000 11 0; ./further null 1000 12 0) > noise_runs/further_detectors_noise.txt; fi
python3 -c "import numpy as np; print(*np.median(np.loadtxt('noise_runs/further_detectors_noise.txt'), 0))" > further_detectors_thresholds.txt
for q in 1.1 1.25 1.5 2 4 10; do echo $q $(./further delay 4000 21 $q < further_detectors_thresholds.txt); done > further_detectors_delay.txt
for x in 4.67 6.1 8 12 16; do for q in 1.5 4 10; do echo $x $(./detectors delay 2000 31 $q $x $x $x $x 1.6); done; done > high_thresholds.txt
