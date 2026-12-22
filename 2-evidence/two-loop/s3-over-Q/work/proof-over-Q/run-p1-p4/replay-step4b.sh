#!/bin/bash
# replay-step4b.sh -- mirror-relative replay of step 4b of PROOF-S3 section 5 (the frozen readout at p4 = 67108777).
# Written for the public release (S3 writer, 30 Nov 2026). It runs the same commands as the operator record
# run-step4b.sh next to it, which ran on the project workspace and wrote its outputs into this folder. This script
# reads only from the evidence mirror and writes only into a fresh output folder given as an argument; it never
# writes into proof-over-Q/run-p1-p4/ or anywhere else inside the evidence mirror s3-over-Q/ (session 3: FINDING-027).
#
# Usage:  bash replay-step4b.sh <certificates.zip> <fresh output folder>
#   <certificates.zip>  the release's 2-evidence/order-three-code/certificates.zip
#                       (SHA-256 a66f69e4..., the file the runner staged as s3-run-p345/staging/inputs/certificates.zip)
#   Needs Python 3.10 with numpy, and python-flint 0.9.0 for make_detector.py, e.g.
#       pip install --target "$HOME/flintlib" python-flint==0.9.0 ;  export PYTHONPATH="$HOME/flintlib"
#   Runs on one core under nice 19 (the wrapper one() below). Expected, as in STEP-4b.txt: rank 230, detector
#   dimension 32, the rebuilt detector equal array by array to the runner's sealed staging detector, and the readout
#   "exactly one hypothesis passes" with c = 20840421, equal to the frozen readout F4.
set -u
[ $# -eq 2 ] || { echo "usage: bash replay-step4b.sh <certificates.zip> <fresh output folder>"; exit 2; }
HERE="$(cd "$(dirname "$0")" && pwd -P)"
WORK="$(cd "$HERE/../.." && pwd -P)"
MIRROR="$(cd "$WORK/.." && pwd -P)"   # the evidence mirror s3-over-Q/ (it holds work/ and archive/)
CERT="$(cd "$(dirname "$1")" && pwd -P)/$(basename "$1")"
[ -f "$CERT" ] || { echo "no file $1"; exit 2; }
if [ -e "$2" ] && [ -n "$(ls -A "$2" 2>/dev/null)" ]; then echo "output folder $2 exists and is not empty"; exit 2; fi
OUT="$(python3 -I -c 'import os,sys; print(os.path.realpath(sys.argv[1]))' "$2")"   # resolved before anything is created
case "$OUT/" in "$MIRROR"/*) echo "refusing to write inside the evidence mirror $MIRROR: $OUT"; exit 2;; esac
mkdir -p "$OUT"
python3 -c "import flint,sys; sys.exit(0 if flint.__version__=='0.9.0' else 1)" 2>/dev/null || echo "warning: python-flint 0.9.0 not found (make_detector.py needs it)"
echo "certificates.zip: $(sha256sum "$CERT" | cut -c1-64)"
D="$OUT/p4-readout"; mkdir -p "$D/pkg"
cd "$WORK"
one() { nice -n 19 taskset -c 0 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 "$@"; }
PKG="$WORK/strategy/agent-B/stages/package-v1.1"
{
echo "== shared package manifest"; (cd "$PKG" && sha256sum -c SHA256SUMS | tail -3)
echo "== rebuild detector for 67108777"
one python3 -B "$PKG/make_detector.py" "$CERT" "$WORK/audit-twisted/replay/d9/d9-mixed-result.json" "$D/detector_67108777.npz" 67108777
echo "exit $?"
sha256sum "$D/detector_67108777.npz" "$WORK/s3-run-p345/staging/package-v1.1/detector_67108777.npz"
echo "== array comparison with the runner's sealed staging detector"
one python3 -I -c "
import numpy as np,sys
a=np.load(sys.argv[1]); b=np.load(sys.argv[2])
ka=sorted(a.files); kb=sorted(b.files); print('keys', ka, 'same keys', ka==kb)
print('all arrays equal', all(np.array_equal(a[k],b[k]) for k in ka) if ka==kb else False)
" "$D/detector_67108777.npz" "$WORK/s3-run-p345/staging/package-v1.1/detector_67108777.npz"
echo "== readout with the shared package code and the rebuilt detector"
cp "$PKG"/*.py "$D/pkg/"; cp "$D/detector_67108777.npz" "$D/pkg/"
(cd "$D/pkg" && one python3 -I -B readout.py "$WORK/s3-run-p345/p4/s3_result_67108777.json" --json "$OUT/OUT-4.json")
echo "exit $?"
echo "== compare with the runner's frozen readout F4"
one python3 -I -c "
import json,sys
a=json.load(open(sys.argv[1])); b=json.load(open(sys.argv[2]))
keys=['prime','complete','passing_hypotheses','eps','signs','c','package_version']
print({k:(a.get(k)==b.get(k)) for k in keys}); print('c', a.get('c'), b.get('c'))
" "$OUT/OUT-4.json" "$WORK/s3-run-p345/p4/READOUT-67108777.json"
} > "$OUT/STEP-4b.txt" 2>&1
echo done >> "$OUT/STEP-4b.txt"
