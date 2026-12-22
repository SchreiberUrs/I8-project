#!/usr/bin/env bash
# Replay of AUDIT-premises.md (audit of P_int and P_cmp), I8 project, 20 Nov 2026.
# Usage:  bash replay_all.sh <path-to-I8-workspace> [--heavy]
# Writes nothing into the workspace: every input listed in INPUTS-sha256.txt is first copied
# into a fresh scratch tree, and every script runs there.
# Needs: python3 (3.10+), sympy 1.14, numpy (for track B and D2 scripts). --heavy adds the two
# exact CJS gravitino-loop runs of track D (about 13 + 17 min, one process each).
set -euo pipefail
WS=$(cd "$1" && pwd); HEAVY=${2:-}
HERE=$(cd "$(dirname "$0")" && pwd)
T=$(mktemp -d); echo "scratch tree: $T"
cd "$WS"
sha256sum -c "$HERE/INPUTS-sha256.txt" --quiet && echo "inputs: $(wc -l < "$HERE/INPUTS-sha256.txt") files, all hashes OK"
awk '{print $2}' "$HERE/INPUTS-sha256.txt" | while read -r f; do mkdir -p "$T/ws/$(dirname "$f")"; cp "$f" "$T/ws/$f"; done
W="$T/ws"

echo "== 1. independent audit checks (expected result hashes in AUDIT-premises.md, section 8)"
mkdir -p "$T/ip"; cp "$HERE"/scripts/ip*.py "$T/ip/"
( cd "$T/ip"
  for s in ip1_projector_coeffs ip2_wishart_multiplier ip3_edge_collapse ip4_domain; do
    python3 -B "$s.py" > "$s.txt"; echo "$s: $(grep 'result sha256' "$s.txt")"; done
  python3 -B ip5_arith.py "$W/loop/two-loop-B/work" > ip5_arith.txt; echo "ip5_arith: $(grep 'result sha256' ip5_arith.txt)" )

echo "== 2. track D replays (REPORT-D-0001 / -0002)"
mkdir -p "$T/D1"; cp "$W"/loop/two-loop-D/work/*.py "$T/D1/"
( cd "$T/D1"
  for s in gr_identities normal_wishart vva_gr vva_remnant2 vva_detector qed3_twoloop qed3_diag; do
    python3 -B "$s.py" > "$s.txt"; echo "$s: $(grep 'result sha256' "$s.txt" | tail -1 || true)"; done
  tail -2 qed3_diag.txt
  sha256sum vva_gr.out vva_remnant2.out vva_detector.out normal_wishart.out qed3_twoloop.out )
mkdir -p "$T/D2"; cp "$W"/loop/two-loop-D/work/D2/{cliff11.py,grav_rs_loop.py,grav_rs_plane2.py,grav_rs_post.py,grav_rs_loop.out,grav_rs_plane2.out} "$T/D2/"
( cd "$T/D2"
  python3 -B grav_rs_post.py grav_rs_loop.out | tail -1; python3 -B grav_rs_post.py grav_rs_plane2.out | tail -1
  if [ "$HEAVY" = "--heavy" ]; then
    rm -f grav_rs_loop.out grav_rs_plane2.out
    python3 -B grav_rs_loop.py 4 | tail -1; python3 -B grav_rs_plane2.py | tail -1
    sha256sum grav_rs_loop.out grav_rs_plane2.out
  fi )

echo "== 3. track B, REPORT-B-0020: fourteen recomputations against their receipts, manifest and consistency"
( cd "$W/loop/two-loop-B/work"
  for n in inputs projectors four_graviton pauli source_bubble cs_volume cs_contact projected_cs cs_evanescent \
           conditional forest_bubbles edge_collapse wick_sources comparison_tests; do
    python3 -X utf8 -B "B20_$n.py" --verify > "$T/B20_$n.txt" 2>&1 && echo "B20_$n.py --verify: PASS" || echo "B20_$n.py --verify: FAIL"; done
  python3 -B - <<'EOF'
import json, hashlib
from pathlib import Path
m = json.load(open('B20-manifest.json')); tr = Path('..').resolve()
ok = sum(hashlib.sha256((tr/k).resolve().read_bytes()).hexdigest() == v for k, v in m.items())
print('B20 manifest entries', len(m), 'hash-equal', ok)
import B20_replay; B20_replay.consistency(); print('B20_replay.consistency(): PASS')
EOF
)

echo "== 4. theorist S3 normal-Wick replay"
( cd "$T"; cp "$W/work/two-loop-strategy/verify_normal_wick.py" .; python3 -B verify_normal_wick.py | tail -2 )
echo "done; scratch tree left at $T"
