#!/bin/sh
cd <private-archive>/D6/f
export OMP_NUM_THREADS=1
for P in a b; do python3 -B d6_gen.py p1p2 gauge2 $P > run_p1p2_gauge2_$P.out 2>&1; done
python3 -B d6_merge.py p1p2 gauge2 a b > d6_merge_p1p2_gauge2.log 2>&1
./run_asm.sh gauge2
