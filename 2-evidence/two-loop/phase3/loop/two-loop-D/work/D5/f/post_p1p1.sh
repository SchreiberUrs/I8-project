#!/bin/bash
cd <private-archive>/D5/f
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for c in gauge1 mutation control; do
  while [ ! -f d5_numer_p1p1_$c.json ]; do sleep 20; done
  sleep 5
  python3 -B d5_assemble.py p1p1_$c S > d5_assemble_p1p1_${c}_S.log 2>&1
  python3 -B d5_assemble.py p1p1_$c Q 1/7 > d5_assemble_p1p1_${c}_Q17.log 2>&1
  python3 -B d5_limits.py p1p1_$c > d5_limits_p1p1_$c.log 2>&1
  python3 -B -u d5_breakdown.py p1p1_$c > d5_breakdown_p1p1_$c.log 2>&1
  if [ $c = gauge1 ]; then python3 -B -u d5_qscan.py p1p1_$c 40 > d5_qscan_p1p1_$c.log 2>&1; fi
  echo "$c post done" >> post_p1p1.progress
done
echo POSTDONE > post_p1p1.done
