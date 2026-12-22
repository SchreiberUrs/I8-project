#!/bin/sh
cd <private-archive>/D6/f
C=$1
python3 -B d6_assemble.py p1p2_$C S > d6_assemble_p1p2_${C}_S.log 2>&1
python3 -B d6_assemble.py p1p2_$C Q 1/7 > d6_assemble_p1p2_${C}_Q17.log 2>&1
python3 -B d6_limits.py p1p2_$C > d6_limits_p1p2_${C}.log 2>&1
python3 -B d6_breakdown.py p1p2_$C > d6_breakdown_p1p2_${C}.log 2>&1
echo done > asm_${C}.done
