#!/bin/sh
# Replays the stage-2 computations and rewrites outputs/*.log.  About 12 minutes on one core.
# Requirements: python3 with numpy and sympy.
set -e
cd "$(dirname "$0")/scripts"
mkdir -p ../outputs ../inputs
run() { echo "== $1"; python3 -u $2 > ../outputs/$1.log 2>&1; tail -n 1 ../outputs/$1.log; }
run 10_conventions "10_conventions.py"
run 11_polarizations "11_polarizations.py"
run 20_three_point_structures "20_three_point_structures.py"
run 21_three_point_seeds "21_three_point_seeds.py"
run 40_ward_cohomology_table "40_ward_cohomology.py table"
run 40_ward_cohomology_D16_seed11 "40_ward_cohomology.py 16 0 11"
run 41_four_graviton_count "41_four_graviton_count.py"
run 42_weight_six_contacts "42_weight_six_contacts.py"
run 50_ceiling "50_ceiling.py"
run 40_ward_cohomology_D18_r0 "40_ward_cohomology.py 18 0"
echo "== summary"
grep -l "CHECK FAILED" ../outputs/*.log || echo "no failed checks"
