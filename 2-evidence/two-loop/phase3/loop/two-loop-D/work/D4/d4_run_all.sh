#!/bin/bash
# one process at a time
cd <private-archive>/D4
for c in gauge1 control mutation gauge2; do
  python3 -B -u d4_fast.py $c > d4_$c.log 2>&1
done
