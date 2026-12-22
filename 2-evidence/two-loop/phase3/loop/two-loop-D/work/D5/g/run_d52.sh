#!/bin/bash
cd <private-archive>/D5/g
python3 -B -u d5g_probe.py > d5g_probe.log 2>&1
python3 -B -u d5g_fast.py gaugeH > d5g_gaugeH.log 2>&1
python3 -B d5g_assemble.py gaugeH S > d5g_assemble_gaugeH_S.log 2>&1
python3 -B d5g_assemble.py gaugeH Q 1/7 > d5g_assemble_gaugeH_Q17.log 2>&1
echo DONE > d52.done
