#!/bin/sh
cd <private-archive>/D7/f
export OMP_NUM_THREADS=1 MAXG=1
while true; do python3 -B d7_gen.py gauge1 $1 >> run_p2p2_gauge1_$1.out 2>&1; rc=$?; [ $rc -eq 3 ] || break; done
echo "run finished rc=$rc" >> run_p2p2_gauge1_$1.out
