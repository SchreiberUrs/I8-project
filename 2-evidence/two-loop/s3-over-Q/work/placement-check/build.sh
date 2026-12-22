#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
for prime in 67108837 60000011; do
    gcc -O3 -std=c11 -fPIC -shared -DPRIME="$prime" evaluator.c -o "independent_${prime}.so"
done
gcc -O3 -std=c11 -DEXACT_POLY -DSLOW_MOMENTS -fPIC -shared evaluator.c -o independent_exact.so
gcc -O3 -march=native -fwrapv -std=c11 -DEXACT_POLY -DPACKED -DCHAIN_FIRST -fPIC -shared evaluator.c -o packed.so
gcc -O3 -march=native -fwrapv -std=c11 -DEXACT_POLY -DPACKED -fPIC -shared evaluator.c -o packed_split.so
