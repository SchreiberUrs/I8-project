#!/bin/sh
cd <private-archive>/D6/f
export OMP_NUM_THREADS=1
for C in gauge1 mutation control; do python3 -B d6_gen.py p1p2 $C a > run_p1p2_${C}_a.out 2>&1; done
