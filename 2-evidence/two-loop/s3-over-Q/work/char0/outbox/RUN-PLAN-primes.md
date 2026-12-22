# Three further S3 orientation-2 collections

**Conditional — controller decision.** After the second collection completes, use primes **67108819**, **67108777**, **67108763**, in that order, with five workers on one prime at a time. FOLLOWUP-002 records approval subject to independent acceptance of the rational bound and a proof of the registered orientation relation. The commands below are for the later controller-led run. They produce the 262 bounded rows before detector projection. This plan contains no observed or expected coefficient, detector value, or collection residue.

| Sequence | Prime | Required orientation coverage | Frozen detector | Frozen golden |
|---:|---:|---|---|---|
| **Checked.** 1 | 67108859 | Version 1.0, both | Present | Present |
| **Reported.** 2 | 67108837 | Version 1.1, orientation 2, in progress at 08:47 UTC on 26 November | Present | Present |
| **Checked.** 3 | 67108819 | Version 1.1, orientation 2 | Present and subject to an independent rebuild | Generate |
| **Checked.** 4 | 67108777 | Version 1.1, orientation 2 | Generate | Generate |
| **Checked.** 5 | 67108763 | Version 1.1, orientation 2 | Generate | Generate |

**Checked.** All five are distinct primes in the supported interval, coprime to the common denominator, and belong to the frozen eight-prime self-test list. The three new primes were chosen by package order and existing coverage.

## Preparation on one core

**Conditional — private staging.** Use Bash on Linux/WSL with GCC, Python 3, NumPy and a Python with NumPy plus python-flint. Set `BASE` to a fresh absolute directory on the controller's private compute disk, `CERT` to an authenticated private copy of the release's `certificates.zip` and `BUILD_PY` to the absolute path of the Python with FLINT. Set `W` to the private project root. Work from a copy of the 18 manifest entries and the manifest. Kernel builds and new calibration files then stay in the staging directory.

```bash
set -euo pipefail
: "${BASE:?absolute fresh private staging directory}"
: "${CERT:?absolute path to private certificates.zip}"
: "${BUILD_PY:?absolute path to Python with numpy and flint}"
W="${W:-/mnt/c/Users/us13/Dropbox/nLab materials/I8-workspace}"
SRC="$W/work/strategy/agent-B/stages/package-v1.1"
MIXED="$W/work/audit-twisted/replay/d9/d9-mixed-result.json"
PKG="$BASE/package-v1.1"
LOG="$BASE/preflight"
mkdir -p "$PKG" "$LOG" "$BASE/collections" "$BASE/tmp"
export TMPDIR="$BASE/tmp" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
one() { nice -n 19 taskset -c 0 "$@"; }
check_file() { printf '%s  %s\n' "$1" "$2" | one sha256sum -c -; }
check_file 26e975c8e5e2466269cc3ee8fb317ecae0f9538b95bd38d7619c5c07e2dce5c8 "$SRC/SHA256SUMS"
one cp "$SRC/SHA256SUMS" "$PKG/"
while read -r digest member; do one cp "$SRC/$member" "$PKG/$member"; done < "$SRC/SHA256SUMS"
cd "$PKG"
one sha256sum -c SHA256SUMS
check_file a66f69e48ab9fe05546e7998cf32c22e3d3c9725e9c08e6c3a89f4802d6c6edf "$CERT"
check_file 43c5cbcab5ae4b21580423c0cd0d0bc91894f0fb7bdf0cf9df32f9262cf14cfc "$MIXED"
one "$BUILD_PY" -B -c 'import flint, numpy'
```

**Conditional — detector generation.** The frozen builder solves for the rational matrix, checks rational rank 230 and that the released row annihilates the matrix, and checks invertibility of each denominator at the prime before reduction. It prints the physical-column equality without asserting it. The explicit log check below makes agreement on all 262 entries mandatory. The shipped 67108819 file is retained and compared array by array with a new build. The other two builds take the standard package filenames.

```bash
for p in 67108819 67108777 67108763; do
    export I8_PRIME="$p"
    file="$PKG/detector_$p.npz"
    dest="$file"
    if [[ "$p" == 67108819 ]]; then dest="$LOG/rebuilt-detector_$p.npz"; fi
    one "$BUILD_PY" -B make_detector.py "$CERT" "$MIXED" "$dest" "$p" > "$LOG/detector_$p.log"
    grep -Fqx 'P = G.c equals physical_rows of d9-mixed-result.json on all 262 tests: True' "$LOG/detector_$p.log"
    one python3 -B - "$file" "$dest" "$p" <<'PY'
import sys
import numpy as np
import readout as r
with np.load(sys.argv[1], allow_pickle=False) as a, np.load(sys.argv[2], allow_pickle=False) as b:
    assert set(a.files) == set(b.files) == {"M", "P", "released_row", "prime"}
    assert all(np.array_equal(a[k], b[k]) for k in a.files)
    assert a["M"].shape == (262, 430) and a["P"].shape == a["released_row"].shape == (262,)
    assert int(a["prime"]) == int(sys.argv[3])
r.setup(int(sys.argv[3]))
PY
    one python3 -B readout.py --synthetic 20 --prime "$p" > "$LOG/synthetic_$p.log"
done
```

**Conditional — acceptance.** `readout.setup` must find modular rank 230, left-kernel dimension 32, \(NM=0\), nonzero \(NP\), and a released row that kills \(M\). Expect 20/20 planted readouts and zero random-control successes at each selected prime. The package's three-prime chain test uses its first three available detectors, so the per-prime tests above cover the fourth and fifth detectors separately.

**Conditional — golden generation and validation.** Generate golden files for deterministic placements only, under the default two-orientation self-test convention. Each file must contain one placement per shape with both S3 orientation arrays on all 262 rows and all ten Ward arrays. The frozen self-test anchors the chain to the version 1.0 golden and compares a reconstruction from seven primes against the eighth. The extra call below puts each new target last in turn, checks it against a prediction made without its residues, and requires the corrupted-residue control to fail. It changes the self-test's prime ordering in memory for this extra check. Same-driver golden generation alone cannot independently establish arithmetic correctness.

```bash
for p in 67108819 67108777 67108763; do
    export I8_PRIME="$p"
    one python3 -B selftest.py make-golden "$PKG/golden_$p.json"
    one python3 -B i8theta.py selftest > "$LOG/selftest_$p.log"
    grep -Fqx "package version 1.1, prime $p; SELFTEST PASSED" "$LOG/selftest_$p.log"
    one python3 -B - "$p" <<'PY'
import json, sys
from pathlib import Path
import selftest as s
p = int(sys.argv[1])
g = json.loads(Path(f"golden_{p}.json").read_text())
old = json.loads(Path("golden_67108859.json").read_text())
assert g["prime"] == p and len(g["cases"]) == 5
assert [(c["shape"], c["placement"]) for c in g["cases"]] == [(c["shape"], c["placement"]) for c in old["cases"]]
for c in g["cases"]:
    assert len(c["s3"]) == 2 and all(len(row) == 262 for row in c["s3"])
    assert len(c["ward"]) == 10 and all(len(row) == 4 for row in c["ward"])
s.PRIMES_TEST = tuple(q for q in s.PRIMES_TEST if q != p) + (p,)
n, good, height, anchor, control, order = s.cross_prime()
assert order[-1] == p and n == good == 2820 and anchor and control
print("held-out golden check passed", p, good)
PY
    one sha256sum "detector_$p.npz" "golden_$p.json" > "$LOG/calibration_$p.sha256"
done
one sha256sum -c SHA256SUMS
```

**Conditional — expected checks.** All seven self-test sections must pass. The plan counts are 32, 160, 320, 640, 960 nonzero-Jacobian assignments by shape. All direct kernel and orbit comparisons agree. The five golden placements match. The three skeleton checks link all five shapes and detect the chart-sign control. All 2,820 cross-prime predictions agree, the old golden reproduces, and a changed residue is detected. The planted reconstruction chain yields 8/8 and rejects its controls. Freeze the three calibration manifests and logs before production.

**Forecast — preparation.** Allow 5–10 single-core CPU-minutes per new prime, about 15–30 CPU-minutes in total, including the extra held-out check. The archived second-prime self-test transcript took 223 elapsed seconds on that run. Build duration, scheduling and the held-out check affect the new timings. These commands were verified against the frozen source; preparation of the three filesets belongs to the future run.

## Production, collection and integrity

**Conditional — later launch.** Confirm the independent bound audit and the orientation theorem cover the signed shape sum, charged pair, denominator and fixture used here, and accept the complete second-prime collection. Use five single-thread workers once the controller allocates their cores. Give each prime a separate absolute output directory. The launcher removes stale locks at startup, so there must be just one launcher per output directory. On a restart use the same prime, orientation and directory after the former launcher and workers have stopped. Run the following in the staged package on a shell with five available CPUs. `one` is reserved for preparation and collection.

```bash
for p in 67108819 67108777 67108763; do
    export I8_PRIME="$p"
    out="$BASE/collections/OUT-$p-o2"
    one sha256sum -c SHA256SUMS
    one sha256sum -c "$LOG/calibration_$p.sha256"
    nice -n 19 python3 -B run_all.py --orientations 2 --workers 5 --out "$out"
    one python3 -B i8theta.py collect s3 "$out" > "$LOG/collect_$p.log"
    grep -Fq '6720 of 6720 units present; 967680 canonical placements;' "$LOG/collect_$p.log"
    one python3 -B - "$out" "$p" <<'PY'
import json, sys
from pathlib import Path
import numpy as np
import i8theta as t
base = Path(sys.argv[1])
p = int(sys.argv[2])
info = {"mode": "s3", "prime": p, "package_version": "1.1", "orientations": [2]}
assert json.loads((base/"RUN-INFO.json").read_text()) == info
doc = json.loads((base/"s3_result.json").read_text())
assert all(doc[k] == v for k, v in info.items()) and doc["complete"] is True
shapes = ["166", "256", "346", "355", "445"]
expected = {f"s3_{si}_{ai:04d}_{c:03d}.npz" for si, ai, c in t.units()}
assert len(expected) == 6720 and expected == {f.name for f in base.glob("s3_*.npz")}
counts = [0]*5
for name in sorted(expected):
    si = int(name.split("_")[1])
    with np.load(base/name, allow_pickle=False) as u:
        assert int(u["prime"]) == p and u["orientations"].tolist() == [2]
        a = u["sums"]
        assert a.shape == (2,262) and a.dtype.kind in "iu"
        assert ((0 <= a) & (a < p)).all() and not a[0].any()
        counts[si] += int(u["placements"])
assert counts == [115200,230400,230400,184320,207360]
assert set(doc["per_shape"]) == set(shapes)
for pair in doc["per_shape"].values():
    assert len(pair) == 2 and all(len(row) == 262 for row in pair)
    assert all(type(x) is int and 0 <= x < p for row in pair for x in row)
    assert not any(pair[0])
PY
    (cd "$out" && one sha256sum RUN-INFO.json s3_*.npz s3_result.json > "$LOG/collection_$p.sha256")
done
```

**Conditional — collection evidence.** Retain the raw units, collector logs, `RUN-INFO.json`, raw `s3_result.json` and their checksums. Verify each manifest from the directory its paths are relative to. The five arrays are \(2\times262\); for a single-orientation run the first row of each array is padding. The original version 1.0 result supplies real data for both orientations. Check the controller's original receipts for primes one and two, including completeness and the orientation-2 coverage required here. The CRT input is the raw per-shape JSON from each prime.

**Reported and forecast — cost.** FOLLOWUP-002 quotes about 90 CPU-hours for the three runs. The recorded second-prime twelve-minute benchmark (`work/s3-run-p2/BENCHMARK.md`) measured 5.33 placements/s with five workers. At that rate, 967,680 placements take 50.4 wall-hours per prime, about 151 wall-hours sequentially. That occupies about 252 worker-hours per prime, or 756 worker-hours for three. Actual process CPU depends on occupancy and scheduling. The collector sums elapsed unit times, so its printed “CPU-hours” are summed worker elapsed times. Use the completed second run's measured CPU accounting, if available, to revise the resource forecast before launch. A hard 90 process-CPU-hour ceiling would need reconciliation with the achievable throughput.

## Centered CRT and the theorem

**Proved — product check.** For the registered orientation-2 raw sum \(X_2\), the original sealed bound gives \(D_X=15559084148402995200000\) and \(\|D_XX_2\|_\infty\le B_2=53249157199923447662626928276275200000\). The four-prime prefix product is 20282360037730328997864673906829. The five-prime product is **1361124092852715706629727907285671442527**, strictly greater than **106498314399846895325253856552550400000** \(=2B_2\). Its factor over the threshold is about 12.78. Thus each scaled row has at most one representative inside the proved interval.

**Conditional — final consumer.** Set `R2` to the absolute path of the authenticated complete second-prime `s3_result.json` and keep the private workspace reference tree available for the fixed rational detector. The consumer verifies primality and coverage, sums the five shapes at each prime, multiplies by \(D_X\), checks the product and each centered integer against the bound, and only then applies the fixed integer detector \(N\). Its `orientation2` mode uses \(A_2=X_2/4\). Preserve its exit status and transcript. The transcript contains scientific values.

```bash
: "${R2:?absolute path to authenticated complete second-prime collection}"
R1="$W/work/s3-run/results/s3_result.json"
C="$W/work/char0"
check_file 9beaf6b80716324e283696a95e49efb1d59cd4374496b1645bd1646231b2ad4e "$R1"
check_file eaf655f9f0870bc54154465747ab7fae6c9aa605cb94164ccbc538a4754ff359 "$C/check_projection.py"
(cd "$C/outbox" && one sha256sum -c COMMIT-char0.txt)
for p in 67108819 67108777 67108763; do
    (cd "$BASE/collections/OUT-$p-o2" && one sha256sum -c "$LOG/collection_$p.sha256" > "$LOG/recheck_$p.log")
done
one python3 -B "$C/check_projection.py" orientation2 "$R1" "$R2" \
    "$BASE/collections/OUT-67108819-o2/s3_result.json" \
    "$BASE/collections/OUT-67108777-o2/s3_result.json" \
    "$BASE/collections/OUT-67108763-o2/s3_result.json" > "$LOG/exact-orientation2.txt" 2>&1
```

**Conditional — conclusion.** On verified complete inputs and an accepted bound, the 262 raw orientation-2 rows are recovered exactly over \(\mathbb Q\), whatever their values. The fixed nonzero pivot of \(NP\) determines the candidate coefficient. Passing all 31 rational conditions and the separate registered-coefficient comparison proves \(N(X_2/4)=c\,NP\) with that coefficient on these tests. A failing proportionality condition or a different pivot coefficient gives an exact contrary result once input integrity and the bound have been verified. If the independent orientation theorem establishes \(N(X_1+X_2)=0\) for the registered sum, then \(N((X_2-X_1)/8)=N(X_2/4)\) and the same conclusion holds for the full signed detector. Extension beyond this released finite fixture needs separate mathematical input.
