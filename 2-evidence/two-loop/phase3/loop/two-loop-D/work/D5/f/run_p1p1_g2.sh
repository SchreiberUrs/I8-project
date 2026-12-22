#!/bin/bash
# second gauge pair for [P1P1], on the core freed by D5.2
cd <private-archive>/D5/f
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
while [ ! -f ../g/d52.done ]; do sleep 20; done
python3 -B -u d5_gen.py p1p1 gauge2 >> d5_p1p1_gauge2.log 2>&1
c=gauge2
python3 -B d5_assemble.py p1p1_$c S > d5_assemble_p1p1_${c}_S.log 2>&1
python3 -B d5_assemble.py p1p1_$c Q 1/7 > d5_assemble_p1p1_${c}_Q17.log 2>&1
python3 -B d5_limits.py p1p1_$c > d5_limits_p1p1_$c.log 2>&1
python3 -B -u d5_breakdown.py p1p1_$c > d5_breakdown_p1p1_$c.log 2>&1
echo DONE > p1p1_g2.done
