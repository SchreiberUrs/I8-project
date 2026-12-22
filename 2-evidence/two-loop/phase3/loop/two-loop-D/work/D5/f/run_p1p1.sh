#!/bin/bash
cd <private-archive>/D5/f
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for c in gauge1 mutation control; do
  python3 -B -u d5_gen.py p1p1 $c >> d5_p1p1_$c.log 2>&1
done
echo DONE > p1p1.done
