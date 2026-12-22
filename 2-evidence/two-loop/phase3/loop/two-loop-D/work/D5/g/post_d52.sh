#!/bin/bash
cd <private-archive>/D5/g
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
while [ ! -f d52.done ]; do sleep 20; done
python3 -B d5g_limits.py gaugeH > d5g_limits_gaugeH.log 2>&1
python3 -B -u d5g_breakdown.py gaugeH > d5g_breakdown_gaugeH.log 2>&1
python3 -B -u d5g_qscan.py gaugeH 40 > d5g_qscan_gaugeH.log 2>&1
python3 -B d5_table.py d5g gaugeH > d5g_table.md 2>&1
echo POSTDONE > post_d52.done
