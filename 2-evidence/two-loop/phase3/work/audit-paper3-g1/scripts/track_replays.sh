#!/bin/bash
# Replay of the tracks' OWN receipts (not independent code) in an isolated copy.
# Layout required (copy, never run inside the live loop folders):
#   ROOT/I8/...                         (release files listed in replay_B1.py INPUTS)
#   ROOT/I8-workspace/loop/two-loop-B/{work,inbox,outbox}   (files listed in the audit report, §3 replays)
#   ROOT/I8-workspace/loop/two-loop-A/{work,inbox,outbox}
# Usage: bash track_replays.sh ROOT OUTDIR      (Python >= 3.11, numpy, python-flint)
set -u
ROOT=$1; OUT=$2; mkdir -p "$OUT"
cd "$ROOT/I8-workspace/loop/two-loop-B/work" && python3 -B -E -s replay_B1.py > "$OUT/replay_B1.log" 2>&1; echo "replay_B1 exit $?"
python3 -B -E -s replay_B3.py > "$OUT/replay_B3.log" 2>&1; echo "replay_B3 exit $?"
cd "$ROOT/I8-workspace/loop/two-loop-A/work"
for s in A0004_vacuum A0004_tensor A0004_double_box physical_gravitino_cut A0003_controls pentagon_gauge; do
  python3 -B -E -s $s.py > "$OUT/$s.out" 2>"$OUT/$s.err"; echo "$s exit $?"; done
python3 - "$OUT" << 'PY'
import json,sys
out=sys.argv[1]
for s,r in [('A0004_vacuum','A0004-vacuum.json'),('A0004_tensor','A0004-tensor.json'),('A0004_double_box','A0004-double-box.json'),
            ('physical_gravitino_cut','A0003-pentagon.json'),('A0003_controls','A0003-controls.json'),('pentagon_gauge','A0003-gauge.json')]:
    print(s, 'MATCH' if json.load(open(f'{out}/{s}.out'))==json.load(open(r)) else 'DIFF')
PY
