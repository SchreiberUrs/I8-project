#!/bin/bash
# post-processing of one case after generation (two sandbox cores: qscan in parallel with the rest)
cd <private-archive>/D4
c=${1:-gauge2}
python3 -B -u d4_qscan.py $c 40 > d4_qscan_$c.log 2>&1 &
python3 -B d4_assemble.py $c S > d4_assemble_${c}_S.log 2>&1
python3 -B d4_assemble.py $c Q 1/7 > d4_assemble_${c}_Q17.log 2>&1
python3 -B d4_limits.py $c > d4_limits_$c.log 2>&1
python3 -B -u d4_breakdown.py $c > d4_breakdown_$c.log 2>&1
python3 -B d4_spot.py $c > d4_spot_$c.log 2>&1
wait
python3 -B d4_table.py gauge1 gauge2 mutation control > d4_table.md 2>&1
echo POSTDONE > d4_post_$c.done
