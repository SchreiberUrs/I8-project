#!/bin/sh
# Replays every computation and writes the logs to ../outputs/ .  Needs python3 with sympy and mpmath.
#   total run time: under a minute on one core.
set -e
cd "$(dirname "$0")"
mkdir -p ../outputs
for s in 01_masters 02_modelA_sqed3 03_modelA_integrand_check 04_modelA_projected 05_modelB_csmatter 06_modelB_integrand_check 07_modelA_sector 08_free_module_check; do
    echo "== $s"
    python3 -u $s.py > ../outputs/$s.log 2>&1
    tail -n 2 ../outputs/$s.log
done
echo "all logs written to ../outputs/"
