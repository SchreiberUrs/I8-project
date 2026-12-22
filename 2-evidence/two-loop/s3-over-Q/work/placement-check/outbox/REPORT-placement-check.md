# Placement check of the S3 sums

**checked — agree on all 202 placements at both primes and all 5 sampled production units.** The independent evaluator recovered exact rational sums for all 262 rows. Its reductions matched all 211,696 placement entries at 67108837 and 60000011. Three production units contained 960 canonical placements in total. The other two were empty. All 1,310 stored orientation-2 unit entries matched at 67108837.

## Placement and production samples

**checked** Seed 82913061 selected 40 random canonical placements per shape, uniformly within each shape by rejection of zero determinants and duplicates. Two deliberate 355 partners bring the shape counts to 40, 40, 40, 42, 40 in order 166, 256, 346, 355, 445. Of the 355 sample, 4 require a change of representative after exchanging charged labels. On the two deliberate partners the opposite-orientation rational weights are negatives on all 262 rows in both directions.

**checked** Seed 82913062 selected the production files from the lexicographically sorted list. The first draw contained one empty file. Continuing the same generator on remaining files retained another empty unit and supplied a third nonempty unit. All choices preceded inspection of the stored sums. The enumerated placement lists came from the private package’s public placements function.

| Production file | Canonical placements | Matched orientation-2 rows | Nonzero rows |
|---|---:|---:|---:|
| s3_1_0125_003.npz | 240 | 262 | 253 |
| s3_2_0268_001.npz | 240 | 262 | 256 |
| s3_4_0689_001.npz | 0 | 262 | 0 |
| s3_1_0150_005.npz | 0 | 262 | 0 |
| s3_1_0134_000.npz | 480 | 262 | 259 |

## Independent calculation

**checked** Independent code enumerates the 13 mixed-edge orientations, builds the BF and J tensors, contracts the three chains, and integrates sparse monomials in the path offsets. A common denominator 4 × 18! × 27!! clears all baseline moments. The code sums the four horizontal axes and all valid colourings separately for each charged orientation. Integer row weights are divided by the common denominator and reduced as fractions before the modular comparison. No package helper contributes a sign, moment, tensor or determinant to these weights.

**proved** A degree-d monomial in the path mean gives a path factorial denominator (m+d)!. The three path denominators together divide 18! because the three m sum to 10 and the total offset degree is at most eight. The projective Dirichlet exponent totals at most 13, giving odd double factorial at most 27!!. The factor four is the inverse mass. In the inserted-x_A mutation the analogous angular multiple is 29!!.

**checked** The modular worker originally evaluated early batches by finite-field arithmetic. Exact rational replay covered those batches too. The scalar arbitrary-precision and eight-row integer evaluators agreed as fractions on all 2,620 entries of five placements. The five constant-numerator periods also matched the rational anchors in the Schwinger-moment memo. The frozen single-placement call accepted an empty mucache at both primes. No golden or detector for 60000011 was present or generated.

## Convention log

**checked** Zero convention changes after the first comparison. The precomparison commitment still verifies. The change from modular evaluation to batched exact integer moments changed the arithmetic implementation. The frozen README, the Schwinger-moment memo, the twisted status and the two independent theta-test reports supplied the integral and sign conventions. The secondary orientation report §1 supplied explicit charged labels and lifts, and §4 supplied the targeted 355 example. The char0 and unit-audit reports were consulted for context. The expected coefficient and the readout were never used as comparison inputs.

## Mutation tests

**checked** All four mutants used the same seven preselected placements at 67108837, one random draw from each shape and both targeted 355 cases. Each comparison covered 524 entries per placement. A positive signed Jacobian is unaffected by the absolute-value mutation, and a zero baseline remains zero under a sign flip.

| Mutation | Placements detecting it / 7 | Differing entries / 3,668 |
|---|---:|---:|
| Multiply the integration measure by x_A | 7 | 3,516 |
| Omit the path-B volume divisor m_B! | 7 | 3,516 |
| Negate the chart sign | 7 | 3,516 |
| Replace the signed integer Jacobian by its absolute value | 3 | 1,498 |

**checked** The first differing entry for each mutant below uses the zero-based placement index in sample.json and zero-based row.

| Mutation | Placement | Orientation | Row | Package | Mutant |
|---|---:|---:|---:|---:|---:|
| Multiply the integration measure by x_A | 0 | 1 | 0 | 65524368 | 43905423 |
| Omit the path-B volume divisor m_B! | 0 | 1 | 0 | 65524368 | 11190231 |
| Negate the chart sign | 0 | 1 | 0 | 65524368 | 1584469 |
| Replace the signed integer Jacobian by its absolute value | 120 | 1 | 0 | 19665437 | 47443400 |

## Scope of T1

**checked** These samples test the package’s complete weight against an independently implemented evaluator, including the signed momentum determinant, Wick parity, chart orientation, all simplex volumes, the angular measure, and the production unit aggregation. The released fixture and the written normalization are shared inputs.

**open** The unsampled placements and production units, enumeration completeness, conversion to physical units, the CRT proof and the projected class equation remain outside this comparison. The finite sample establishes agreement for the entries listed here. It supplies no exhaustive verification of T1.

## Resource use and replay

**checked** The completed primary comparison batches, exact replay and timed pilots used 2.532 CPU-hours in aggregate (7850.3 s primary, 1011.3 s replay, 254.0 s timed pilots). Process startup, compilation, interface probes and interrupted work are additional. On the original run, two logical CPUs times the elapsed wall interval from the initial plan give a conservative ceiling of 3.41 CPU-hours for the numerical work. Numerical subprocesses ran at niceness 19 on the two designated logical CPUs. Each numerical batch had a CPU-time guard of at most 1,150 seconds and each resumed lane a hard lifetime cap of 7,000 CPU-seconds. FOLLOWUP-002 withdrew the earlier pause and single-worker request. The pause lasted from 08:11:51.930153 to 08:14:30.623786 UTC. The two resumed workers set the BLAS, OpenMP, MKL and NumExpr thread counts to one.

**checked** Replay from this agent folder in WSL with a private frozen copy and the same read-only production directory. The scheduler resumes from existing receipts. For a fresh run use a fresh receipt directory by archiving the old one in the agent folder. The sample manifest records the ordered placements.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=.
(cd frozen && sha256sum --quiet -c SHA256SUMS)
(cd outbox && sha256sum -c COMMIT-CONVENTIONS-placement-check.txt)
nice -n 19 taskset -c 0 bash build.sh
nice -n 19 taskset -c 0 python3 -B sample.py
nice -n 19 taskset -c 0 python3 -B extend_sample.py
mkdir -p receipts
nice -n 19 taskset -c 0 python3 -B exact_pilot.py 0 40 80 120 160
PLACEMENT_EXACT_LIB=packed.so PLACEMENT_EXACT_TAG=packed nice -n 19 taskset -c 0 python3 -B exact_pilot.py 0 40 80 120 160
nice -n 19 taskset -c 0 python3 -B validate_pilots.py
nice -n 19 taskset -c 0,1 python3 -B lane.py
nice -n 19 taskset -c 0 python3 -B reconcile.py
nice -n 19 taskset -c 0 python3 -B report.py
(cd outbox && sha256sum -c COMMIT-placement-check.txt)
```

**checked** The input and source manifest has SHA-256 24b56c8462cf09d4474d27c318458690efe2025566e978992ea09aaa23ac3be0. From the agent folder, verify it with `sha256sum -c outbox/AUDIT-FILES.sha256`. Per-unit receipts record each original production file hash.
