#!/bin/bash
# Step 4b (controller, 30 Nov 2026): independent frozen readout at p4.
# The shared package-v1.1 has no detector for 67108777, so the plain step 4 stopped with "no detector".
# Here: rebuild detector_67108777.npz with the package's make_detector.py (python-flint 0.9.0, user site),
# compare it array by array with the runner's sealed staging detector (045c17f6...), then run the shared
# package's readout.py on R4 in a private copy that holds the rebuilt detector. Outputs only in $OUT/p4-readout/.
set -u
WORK="$HOME/mnt/nLab materials/I8-workspace/work"
OUT="$WORK/proof-over-Q/run-p1-p4"
D="$OUT/p4-readout"; mkdir -p "$D/pkg"
cd "$WORK"
one() { nice -n 19 taskset -c 0 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 "$@"; }
PKG="$WORK/strategy/agent-B/stages/package-v1.1"
{
echo "== shared package manifest"; (cd "$PKG" && sha256sum -c SHA256SUMS | tail -3)
echo "== rebuild detector for 67108777"
one python3 -B "$PKG/make_detector.py" "$WORK/s3-run-p345/staging/inputs/certificates.zip" "$WORK/audit-twisted/replay/d9/d9-mixed-result.json" "$D/detector_67108777.npz" 67108777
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
