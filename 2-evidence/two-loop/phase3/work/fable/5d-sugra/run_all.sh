#!/bin/sh
# Replays every computation of REPORT-5d.md and writes the logs to outputs/.
# Requirements: python3 with sympy, mpmath, numpy.   Total run time: about one minute on one core.
set -e
cd "$(dirname "$0")/scripts"
mkdir -p ../outputs
for s in 00_counting 01_theta_residues 02_gram_threshold 03_evanescent_counts 04_bv_auxiliary_toy 05_spin_plane_seed; do
    echo "== $s"
    python3 $s.py > ../outputs/$s.log 2>&1
    tail -n 1 ../outputs/$s.log
done
echo "== summary"
grep -c "FAIL" ../outputs/*.log || true
