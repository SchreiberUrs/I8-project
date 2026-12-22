#!/bin/sh
# Replays the stage-3 computations from a clean state and rewrites outputs/*.log.
# Two streams run side by side; about 80 minutes on two cores (2.5 hours of CPU time), below 3 GB of memory.
# Requirements: python3 with numpy, and python-flint for the large ranks (pip install python-flint).
cd "$(dirname "$0")/scripts"
mkdir -p ../outputs
WARD_CACHE="$(mktemp -d)"; export WARD_CACHE     # a fresh, empty cache: every basis is recomputed
run() { echo "== $1"; python3 -u $2 > ../outputs/$1.log 2>&1; tail -n 1 ../outputs/$1.log; }
(
    run 59_validate_evaluator "59_validate_evaluator.py"
    for D in 8 10 12 14 16; do run 60_ward_n4_D${D}_r0_seed5 "60_ward_cohomology.py 4 $D 0"; done
    for D in 12 14; do
        run 60_ward_n5_D${D}_r0_seed5 "60_ward_cohomology.py 5 $D 0"
        run 60_ward_n5_D${D}_r2_seed5 "60_ward_cohomology.py 5 $D 2"
    done
    run 60_ward_n5_D16_r0_seed5 "60_ward_cohomology.py 5 16 0 5 5000"
    run 61_span_checks_n5_D16 "61_span_checks.py 5 16 0"
) &
(
    run 60_ward_n5_D16_r0_seed11 "60_ward_cohomology.py 5 16 0 11 5000"
    run 60_ward_n5_D16_r2_seed5 "60_ward_cohomology.py 5 16 2 5 5000"
    run 61_span_checks_n5_D14 "61_span_checks.py 5 14 0 --full"
    run 61_span_checks_n5_D16_full "61_span_checks.py 5 16 0 --only-full"
) &
wait
echo "== summary"
bad=0
for f in ../outputs/*.log; do
    tail -n 1 "$f" | grep -q "ALL CHECKS PASSED" || { echo "failed or incomplete: $f"; bad=1; }
done
[ "$bad" = 0 ] && echo "all logs end with ALL CHECKS PASSED"
