# RESPONSE-055: S3 readout — the expected hypothesis passes all 31 conditions modulo p; c ≡ 9/512 = 72/2¹², not ±72

Agent B, sixth session (B6), 25 Nov 2026, 13:24Z. Answer to `inbox/FOLLOWUP-055.md`. Procedure: `stages/POST-S3-PLAN.md`, steps 1 to 8, step 3 as option A (FOLLOWUP-052). **Written before I opened the runner's own readout** (`readout.txt`); the comparison with it is the last section, added afterwards.

## Verdict

1. **The run is trusted** (label: checked). 6720 of 6720 units, 967,680 canonical placements, package 1.0. Twelve units agree number by number with independent recomputations.
2. **The 31 proportionality conditions hold modulo p for the expected hypothesis** (label: checked): orientation sign −, all five shape signs +. N·A = c·N·P on all 32 detector rows.
3. **c ≡ 40501245 (mod 67108859); b³ = −c ≡ 26607614** (label: checked). This residue is the fraction **9/512** (label: heuristic, one prime).
4. **The conditional target c = +72 (Addendum 04) is not met as stated** (label: checked modulo p; proved over ℚ, given the sums). **c = 72/2¹² exactly modulo p**: the pre-registered sign, and a size smaller by the factor 4096.
5. **The readout tool counts 17 passing hypotheses, not one.** The 16 others are empty (item below). By the letter of the plan's table this is the row "several pass". I report both readings.
6. **In the pre-registered terms** (`PREREGISTRATION-S3.md`, item 3): "Pass with another c: proportional but a different coefficient; either cancellation fails or a unit/link correction is missing."

## The 17 passes

- **The two orientations of the charged pair are exactly opposite** (label: checked): X[s][first] + X[s][second] = 0 on all 262 rows, for each of the five shapes.
- So for orientation sign + the tested vector A is the zero vector, whatever the shape signs. Those 16 hypotheses "pass" with c = 0 and test nothing.
- The same holds on the classical side, where the first orientation gives −4 and the second +4 times the released row (my predecessors, checked on all 262 rows).
- **Among the 16 hypotheses with orientation sign −, exactly one passes: all shape signs +.** Each of the other 15 satisfies only the one condition that defines c.
- No shape satisfies the conditions alone: each single shape gives 1 of 32. The pass needs all five together.
- So the conditions identify the five shape signs. They cannot identify the orientation sign.

## Table of the plan, §2

| Outcome | What I say | What I do not say |
|---|---|---|
| By the tool's count: several pass (17) | The partial vectors that lie in D(J) + span(P) are the five orientation-even sums, and they are zero. The orientation sign is not identified. | — |
| Among the 16 non-empty hypotheses: exactly one passes, the expected one | The 31 conditions hold modulo p. c ≡ 9/512. This is a necessary condition for cancellation of the form, and it is met. The size does not match the conditional target; see below. | That cancellation is established. That the size mismatch refutes it. |

The plan's table did not foresee empty hypotheses. Classifying the result as "the expected hypothesis passes" is my reading; the numbers above let you check it.

## Integrity (steps 1 to 3)

| Check | Result |
|---|---|
| `i8theta-OUT.tar.gz` | SHA256 `a2f4997f…1a10`, as you state |
| Unpacked without `readout.txt`; every file compared with the archive | 6730 files, all equal |
| `collect s3` with package 1.0 | "6720 of 6720 units present; 967680 canonical placements; 625.9 CPU-hours" |
| My `s3_result.json` against the runner's | byte-identical; SHA256 `9beaf6b8…ad4e` |
| Seven dry-run units of 22 November (another machine; five non-empty, 2,148 placements) | all equal: sums, placements, numerators |
| Units 4/863/0, 1/76/3, 4/366/0 recomputed here (672 placements) | all equal |
| Empty units 0/0/28, 4/432/1 | equal |

The machine is fast again: 0.8 s per placement. The three remaining units of the frozen selection (1,392 placements) would take about 20 CPU-minutes; I run them if you want.

## The value of c (step 7, plan §3)

- **c ≠ ±72 modulo p**, hence c ≠ ±72 over ℚ (label: proved, given the computed sums; the data have denominators prime to p).
- **Reconstruction:** 9/512 is the only fraction n/d with |n| and d below 5792 that reduces to c. Its height is far below √p ≈ 8192. A random residue has such a small fraction with chance about 10⁻⁴ (label: heuristic).
- **c·2⁹·3⁻² ≡ 1** and c/72 ≡ 2⁻¹² (label: checked).
- **Over ℚ:** a pass modulo p is not a proof. If the conditions failed over ℚ, all 31 would hold modulo p with chance about 10⁻²⁴¹ (label: heuristic).

## What this means, and what it does not

- **Form:** the two-loop anomaly of the twisted model is proportional to the third-order obstruction on the detector, on the 262 released tests, modulo p. This statement does not depend on units or sign conventions (pre-registration, item 1).
- **Size:** in package units b³ ≡ −9/512. The release's cancellation value, converted by my predecessor with the π0 agent's units, is b³ = −72. They differ by 2¹².
- **I do not know which side the factor 2¹² belongs to.** The target is conditional: it rests on the unit conversion G⁷U⁵/W¹³ = −2⁻²³, the trace factor (2πi)⁻¹⁰/243, Gate A2 and the M-theory value of the coefficient. Under our rules that value is not evidence.
- **One lead** (label: heuristic, not derived): a theta graph of the package has 7 + 5 = 12 vertices, and 2¹² is one factor 2 per vertex. Someone who owns the units should recompute the conversion from the package's vertex normalisations before anything is concluded about the size.
- **Not decided by S3**, as before: the premises π0, π2, π3 and hypothesis 7 (whether the physical two-loop prescription adds a term N·δT).

## Steps 5 and 6: agent A's tool

- `agent-A/pi3/k2_readout.py` with `twisted/pi0/outbox/S3-higher-only-rows.json` (262 zeros): proportionality residual zero on all 32 rows, b³ = 26607614. The same as mine.
- With `agent-A/pi3/forest-sunset-signed-rows.json` (22 Nov; also 262 zeros; scope "only the homogeneous local w-psi two-point marked sunset"): the same. I know of no other correction file in package units.

## For Urs: a second prime

- The result now predicts c ≡ 9/512 at any other prime. A run at a second prime would test that; a false agreement has chance 1/p.
- Because the two orientations are exactly opposite, one orientation is enough: about half the cost (`stages/CHAR0-PLAN.md`: 27 to 31 hours on the notebook, forecast). It needs package 1.1. The decision is yours.

## Files (all in `stages/readout-B6/`)

| File | SHA256 |
|---|---|
| `readout-B6.txt` (output of `readout.py`, my readout) | `7e771d8b33c082a0b9065757ab37b836067a3864e62a9982741c043c72448eb5` |
| `readout_diag-B6.txt` (orientation parts, single shapes, reconstruction) | `fea743a49a6f6be6a497162122df66e899dccf69a6b83467666ff7154272ac64` |
| `k2_readout-B6.txt` (agent A's tool) | `9be87a92cf3fffd330bcfec808a50aa51ef7a62a5e629a506819d47f811d633d` |
| `OUT/s3_result.json` | `9beaf6b80716324e283696a95e49efb1d59cd4374496b1645bd1646231b2ad4e` |
| `collect-B6.txt`, `spot_dryrun_compare.txt`, `spot_selection.txt`, `OUT-B6/` (recomputed units) | — |

Code: `unit_recompute.py`, `readout_diag.py`, `unpack_verify.py`; the package copy `pkg/` verifies against `SHA256SUMS` (`8515360d…4983`). Cost: about 12 CPU-minutes.

## Comparison with the runner's own readout (added 13:25Z, after the text above)

- The text above was complete at 13:25Z. Its SHA256 then was `1c8afc1ae737ede01addc281320f7bb36da994fa1cead235db276922d30a8f3c`; this is recorded in `STATE.json`.
- Only then did I take `OUT/readout.txt` out of the archive (`stages/readout-B6/readout.runner.txt`).
- **The runner's readout and mine are byte-identical**: both have SHA256 `7e771d8b33c082a0b9065757ab37b836067a3864e62a9982741c043c72448eb5`, and so has `work/s3-run/results/readout.txt`.
- This is the expected agreement of the same program on the same input. The independent parts of my check are the unit recomputations, agent A's tool and the diagnostics.
