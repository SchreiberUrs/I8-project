# Run package: the two-loop anomaly of the twisted model on the 262 released tests (S3)

Strategy agent B, I8 project, 22 November 2026. **Version 1.0** (see `VERSION.txt`). **Nothing here has been run in full.** Urs decides whether it is run.

## What it computes

For every labelled two-loop theta graph `T` with ten legs on the released momenta, in one canonical presentation, the weight

    sigma(T) · (−1)^(n_B) · D(T) · I[N_T]        (modulo the prime 67108859, no symmetry factor)

summed over all graphs, separately for each of the five shapes and for the two orientations of the charged pair, on each of the 262 released tests (four values of `q` summed).

- `I[N_T]`: the integral of the numerator by the formula of `work/two-loop-strategy/TWO-LOOP-PROOFS.md`. *(the formula: reported, not proved by me)*
- `D(T)`: the 10 × 10 determinant of the external momenta; `sigma(T)`: the Wick sign; `(−1)^(n_B)`: the sign of the Schwinger chart, `n_B` = interior vertices of the second path.
- Canonical presentation: of the 2 or 4 placements that present the same graphs (hubs exchanged; two paths of equal length exchanged) only one is computed. This cuts 2,949,120 ordered placements to 967,680. It is justified by the checked independence of the presentation, and the self-test checks it again.

## What it does not do

- It does not fix the relative sign of the five shapes or of the two orientations beforehand. The results are stored separately, and `readout.py` tests all 32 assignments against the 31 conditions. The relative sign and normalization of the shapes are tested by the skeleton identity of the self-test; the relative sign of the two orientations is assumed to be that of the released rows.
- It does not test the formula for the integral on single graphs. That was done blind against an independent derivation on five labelled graphs, one per shape, with one common constant (`work/twisted/shared/theta-tests/COMPARISON.md`).
- It does not convert `b³` into the physical coefficient; that conversion is conditional on the π0 agent's normalization.

## Requirements

Linux or macOS, `gcc`, Python 3.8 or later with `numpy`. No other packages. About 0.5 GB of memory per process.

## Commands

    python3 i8theta.py selftest                               # about 3 minutes; must end with: package version 1.0; SELFTEST PASSED
    python3 i8theta.py plan --count                           # 6720 work units; 967680 canonical placements
    python3 i8theta.py run s3 OUT --worker I --of N           # start one such process for each I = 0 .. N-1
    python3 i8theta.py collect s3 OUT                         # writes OUT/s3_result.json; says whether all units are present
    python3 readout.py OUT/s3_result.json                     # the 32 conditions, for all 32 sign hypotheses; c and b^3
    python3 readout.py --synthetic                            # test of the readout on synthetic input

- Each work unit writes one file `OUT/s3_<shape>_<assignment>_<chunk>.npz`. A unit that has its file is skipped, so every command can be stopped and started again. A unit takes at most about 6 minutes.
- `--max-units K` stops a process after K new units. `--only S,A,C` runs the single unit with shape index S, assignment A, chunk C.
- For a cluster see `RUN-ON-HPC.md`. For one computer see `RUN-ON-NOTEBOOK.md`: `python3 run_all.py --benchmark`, then `python3 run_all.py`.
- Another prime: change `P` in `i8theta.py` (below 2^26), delete `theta_kernel.so` and `golden.json`, run `python3 selftest.py make-golden` on a machine where the package is trusted. A second prime is not needed for the 31 conditions.

## Expected cost

| | Measured here (two cores) | For the full run |
|---|---|---|
| one canonical placement, all 262 rows, both orientations (8,384 numerators) | 0.53, 0.62, 0.68, 0.72, 0.62 s for the five shapes (one work unit each, two processes on two cores) | |
| S3, all 967,680 placements | | **about 175 CPU-hours** (150 to 200) *(measured kernel × counted placements)* |
| 16 processes | | about 11 hours, 8 GB |
| 64 processes | | about 3 hours, 32 GB |

## The Ward-identity mode

    python3 i8theta.py run ward OUT --worker 0 --of 700 --max-units 3
    python3 i8theta.py collect ward OUT

The identity of the ten constant two-forms holds for every placement separately (`outbox/ALERT-ward-identity-is-local.md`). So a few units are a complete check of what it can check, and a full pass (66 CPU-hours) is not useful. `collect ward` must print zeros even when the run is incomplete.

## Output of `collect s3`

`OUT/s3_result.json`: for each shape (`"166"`, `"256"`, `"346"`, `"355"`, `"445"`) an array `[2][262]` of residues: orientation (first: vector at the leg with momentum (0,+1); second: vector at the leg with momentum (−Σh, −1)) × released test. `"complete"` is true only if every unit is present.

## Files

| File | Content |
|---|---|
| `i8theta.py` | driver: enumeration, signs, Jacobian, moment tables, outer loop, collection |
| `theta_kernel.c` | compiled kernel: numerators as sparse polynomials in the 15 loop offsets, union of supports, moment table, contraction |
| `selftest.py`, `golden.json` | self-tests and their reference values |
| `readout.py` | projection on the detector, the 32 sign hypotheses, `c` and `b³`; synthetic tests |
| `detector.npz` | `M` = D(J) on the 262 tests (262 × 430, rank 230 over Q) and `P`, modulo the prime; built from the release's `certificates.zip` (SHA256 a66f69e4…6edf) by `stages/make_detector.py`, where `P` was checked to equal the released rows |
| `RUN-ON-HPC.md` | requirements and commands for a cluster |
| `run_all.py` | one computer: one worker per thread as far as memory allows, progress, forecast, benchmark |
| `RUN-ON-NOTEBOOK.md` | step by step for a Windows notebook (WSL) |
| `released_tests.npy` | the 262 released tests (eight momenta and eight polarizations each), extracted from `d9-ordinary-cubic-frames.bin` of the D9 packet (SHA256 of that file: 2c27c05a…2dd0b) |
| `VALIDATION.txt` | this driver against the independent symbolic program of stage S1, on the author's machine |
| `SHA256SUMS` | checksums of the files above |
| `VERSION.txt` | version, date, the SHA256 of `SHA256SUMS`, and what the self-test covers. A changed package gets a new version number |

## What the self-test checks

1. The compiled numerators against a direct numpy evaluation of the same tensors at random points (independent code).
2. Complete results of five placements against `golden.json`. On the author's machine the driver agreed with an independent symbolic program on 160 + 60 configurations (`VALIDATION.txt`).
3. Independence of the presentation: all presentations of sampled graphs give the same signed result on all rows.
4. The counts 32, 160, 320, 640, 960 of leg assignments with nonzero Jacobian.
5. The skeleton identity: the anomaly vanishes to first order when the vector leg becomes a linear vector field. Three skeletons at generic momenta, in which all five shapes occur. The signed sum must be zero, the parts of the single shapes must not be zero, and the sum without the chart sign must not be zero. This is the test that compares the five shapes with each other (`outbox/RESPONSE-014.md`). It uses a second kernel with larger tables, built from the same source.

## The readout

- Detector: the left kernel `N` of `M` (32 rows). Class equation `A + b³P ∈ D(J)`: `N·A = c·N·P` with `b³ = −c`.
- Row functional of the release, checked for `P` in stage S0b: (second orientation − first orientation)/8.
- Hypotheses: a sign for each shape (the first fixed to +, because an overall sign of `A` only changes the sign of `c`) and the relative sign of the two orientations (expected −, the other is tested too): 32 in all.
- Synthetic test: `A = c·P + (element of D(J))`, split at random over shapes and orientations with planted signs. The readout recovers `c` and the planted signs in 20 of 20 trials and no other hypothesis passes; random input never passes. The chance that a random vector passes for some hypothesis modulo this one prime is at most 32/p³¹, about 10⁻²⁴¹.
- An overall sign of `A`, hence of `b³`, is not determined by the conditions. It rests on the common orientation in the derivation of the signs.
