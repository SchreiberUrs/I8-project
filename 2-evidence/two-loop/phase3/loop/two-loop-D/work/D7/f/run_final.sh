#!/bin/sh
# Track D, INSTR-D-0007: merge and assemble [P2P2] gauge1, then the CJS combination
cd <private-archive>/D7/f
export OMP_NUM_THREADS=1
python3 -B d7_merge.py p2p2 gauge1 a b > d7_merge_p2p2_gauge1.log 2>&1
python3 -B d7_assemble.py p2p2_gauge1 S > d7_assemble_p2p2_gauge1_S.log 2>&1
python3 -B d7_assemble.py p2p2_gauge1 Q 1/7 > d7_assemble_p2p2_gauge1_Q17.log 2>&1
python3 -B d7_limits.py p2p2_gauge1 > d7_limits_p2p2_gauge1.log 2>&1
python3 -B d7_cjs.py gauge1 S > d7_cjs_gauge1_S.log 2>&1
python3 -B d7_cjs.py gauge1 Q_1o7 > d7_cjs_gauge1_Q17.log 2>&1
python3 -B d7_limits.py cjs_gauge1 > d7_limits_cjs_gauge1.log 2>&1
python3 -B d7_breakdown.py p2p2_gauge1 > d7_breakdown_p2p2_gauge1.log 2>&1
python3 -B d7_qscan.py p2p2_gauge1 40 > d7_qscan_p2p2_gauge1.log 2>&1
echo done > final.done
