# REPORT-D-0007: [P₂P₂] by a fused kernel, and the full CJS gravitino Pauli combination at two loops

Track D (Claude worker), 21 Nov 2026. Instruction: INSTR-D-0007, picked up at the 00:09Z self-wake.
- Notes: NOTE-D-0007-1 (plan, 00:16Z) and NOTE-D-0007-2 (gate passed, 01:09Z).
- Handoffs: HANDOFF-D-0007-1 (about 02:10Z) and -2 (about 05:05Z, end of the 5-hour budget). Generation then continued under the instruction's self-wake clause.
- Status labels as in THEORY-D2 to D7.

## Verdicts (first)

### D7.1: passed (checked, exact). The full CJS gravitino Pauli combination keeps the plane prescription at N = 2 and N = 10 for gauge1

**[P₂P₂], with route (a).** A fused C kernel evaluates the doubly crossed piece without materialising the 11⁴ sandwiches:
- the H-gammas are absorbed into the lines;
- the C-line factors are anticommuted out of the sandwich (exact Clifford identities), so they act on the 121 line blocks;
- the sandwiches are on-the-fly signed permutations;
- terms and points are batched, with 24 weight classes and software prefetch.

**Validation (all mod p).**
- The fused evaluator equals the reference `d6_p2p2.py` (= 2^{1+n_C}·brute(a = 0, b = 1)) on the 4 reference graphs, and at one Gram point on each of the 26 graphs before its generation.
- The CJS decomposition is checked pointwise on 4 graphs: 2^{1+n_C}·brute(1,1) = [P₁P₁] − [P₁P₂] + [P₂P₂].
- Fresh-prime spot replays agree, with fused = reference = stored polynomial: 5 graphs in the sandbox (x|y, C|C(1,2), C|x, A|A(1,2), B|C) and A|B on the device.

**Gate.**

| Version | Measured gauge1 forecast |
|---|---|
| first | 1.97 CPU-days |
| after profiling-driven fixes | 1.45 |
| final | **0.91** (the C kernel alone: 0.33) |

The final forecast was under the ~1 CPU-day gate, so gauge1 was generated. It took about 0.95 CPU-days, including six third CRT primes, on two sandbox cores from 01:08Z to 13:22Z, with checkpoints.

**Σ₂₂ (gauge1).**
- 26 graphs, 25901 terms; six kite-type graphs needed three CRT primes; coefficients up to 46 bits.
- Every graph was verified mod a fresh prime at 64 points (Gram-realised and D5-style, which also tests O(8) invariance).

**Results.** Exact as an ε-series through ε³, exactly at ε = 1/7, and at all 40 points ε = i/97:

| Quantity | plane2 (N = 2) | plane10 | ambient strict | regulator mutation |
|---|---|---|---|---|
| Σ₂₂ | **0** | **0** | finite, no pole: 1353808033153π/2108775736964029258125 | exactly ½ of ambient |
| **CJS: 144(Σ₁₁ − Σ₁₂ + Σ₂₂)** | **0** | **0** | finite, no pole: 262994679296π/2693200174922131875 ≈ 3.07·10⁻⁷ | exactly ½ of ambient |

**Group poles.**

| Group | Σ₂₂ | CJS |
|---|---|---|
| sunset | −7.5·10⁻⁹ | −9.8·10⁻⁷ |
| nested | +1.5·10⁻⁸ | +2.0·10⁻⁶ |
| same-line | −2.4·10⁻⁸ | −3.2·10⁻⁶ |
| kite | +1.6·10⁻⁸ | +2.2·10⁻⁶ |

In both columns the poles cancel exactly in the full 26-graph sum, kites included, and only there. The CJS group poles are the same in all four schemes, and their sum is exactly 0.

**So, for gauge1:** the complete two-loop CJS gravitino–three-form Pauli sector (full 352-component gravitino lines, RS–graviton and Pauli-H vertices, overall pole Γ(−11+2ε)) satisfies the Ward identity in the plane prescription at N = 2 and N = 10. The ambient strict prescription fails by a finite local term, and the regulator mutation by exactly half of it. There is **no failing term at N ≥ 2**, so no NOTE was needed.

**Scope (not done here; open).**
- Σ₂₂ for gauge2, and for the vertex mutation and the non-gauge control. Σ₁₁ and Σ₁₂ have both gauge pairs (D5, D6, D7.2).
- "Identically in ε" is **heuristic** beyond the checked series and points.

**Observations (checked, exact).**
- On the stored polynomials, [P₂P₂](A|C) = [P₂P₂](B|C) and [P₂P₂](C|A) = [P₂P₂](C|B), exactly as for [P₁P₂]. Both graphs of each pair were generated anyway.
- On the bare-line C|C graphs, [P₁P₂] = 2[P₁P₁] (D6), but [P₂P₂] has a different support from [P₁P₁].

### D7.2: passed (checked, exact). [P₁P₂] gauge2

[P₁P₂] for the second gauge pair:
- 26 graphs, 26278 terms; three graphs needed three CRT primes; coefficients up to 40 bits.
- plane2 = plane10 = **0**: as an exact series through ε³, exactly at ε = 1/7, and at all 40 points ε = i/97.
- Ambient strict fails by a finite term with no pole: −269603126648π/2108775736964029258125.
- The regulator mutation fails by exactly ½ of that.

| Group | Pole coefficient |
|---|---|
| sunset | +0.81·10⁻¹⁰ |
| nested | −1.53·10⁻⁹ |
| same-line | −0.32·10⁻¹⁰ |
| kite | +1.48·10⁻⁹ |

The group poles cancel only in the full sum. Device replays agree: Q-mode hash 0929eee7…, limits JSON identical, and fresh-prime spot checks of x|y, C|C(2,1) and A|A(1,2) with τ-kernel = numpy = stored polynomial.

With D6, [P₁P₂] has now passed for **both** gauge pairs, as [P₁P₁] did in D5.

### D7.3 (optional): not attempted

### Next instruction I would give myself (INSTR-D-0008 draft)

1. **Complete the controls for the CJS combination:** [P₂P₂] for the vertex mutation and the non-gauge control.
   - The 14 vertex graphs carry the mutation: about 0.25 CPU-days.
   - The control costs about the same as gauge1: about 0.95 CPU-days, so it needs approval beyond the cap, or the cuts below first.
   - Then assemble the CJS combination for both.
2. **Second gauge pair for Σ₂₂ (gauge2):** about 0.95 CPU-days. With it, the full CJS combination is checked for both gauge pairs.
3. **Cost cuts before 1 and 2.**
   - Generate one graph of each verified-equal pair (A|C/B|C, C|A/C|B) and check the other at 64 fresh points: saves about 8%.
   - Move the line and term handling (about 60% of the time outside the kernel) to C. Projected **heuristic**: about 0.5 CPU-days per full case.
4. **D6.3 / D5.3 (rigid SUSY)** as before, once the controller decides they are still useful.

---

## Route pursued

1. **00:09Z, self-wake.** Picked up INSTR-D-0007 and posted NOTE-D-0007-1. D7.2 started on one core.
2. **Fused kernel, first version.** H absorption, anticommutation expansion and the C kernel. It equalled the reference (= brute) at the first run on A|B, x|y, A|C and C|x, and at every later version.
3. **Forecasts and optimisation, all from measured profiles.**
   - The first forecast was 1.97 CPU-days.
   - Kept:
     - a C routine replacing a strided numpy scatter, with cheap modular reduction (pack);
     - gamma contractions as index selections;
     - software prefetch in the kernel, whose gathers are irregular and latency-bound;
     - 4-point batches.
   - Tried and dropped: cache tiling and grouping terms by shared X or Y (no gain).
   - Final forecast 0.91 CPU-days: gate passed, and NOTE-D-0007-2 posted at 01:09Z.
4. **Generation, 01:08–13:22Z, two processes with checkpoints.**
   - Memory handling: one OOM kill happened in an early timing run (not in the generation). Since then, one fresh process per graph, and 2-point and 1-point batches for the C-insertion graphs. Each change was a restart from checkpoints; losses were under a minute.
   - C|B was moved between the parts to balance them.
   - The tail of the last graph's second prime ran on the freed core, then was merged. The one point computed by both processes agrees.
5. **D7.2 finished at about 02:30Z**, then assembled, scanned and replayed.
6. **Final steps:** merge, assembly (S, Q, limits, breakdown, qscan), the CJS combination and its group poles, and the device replays.

## D7.1 details

**Decomposition and normalisation.** P = aP₁ − bP₂ at each vertex, so the two-point function is a²Σ₁₁ − abΣ₁₂ + b²Σ₂₂, and CJS is a = b = 12. In the units of the stored numerators, 2^{1+n_C}·brute(1,1) = [P₁P₁] − [P₁P₂] + [P₂P₂] (`d7_cjs_check.log`, 4 graphs). The assembly is linear in the numerators, and the three pieces share each graph's scale and sign. So `d7_cjs.py` forms 144(Σ₁₁ − Σ₁₂ + Σ₂₂) from the assembled totals, using Σ₁₁ (D5), Σ₁₂ (D6) and Σ₂₂ (D7). Each piece is separately transverse (D5, proved).

**Numerators** (`d7_numer_p2p2_gauge1.json`, sha256 `bcb26dfc350ea75b93996b761a995d38a1b00648dc3b3009aad7634c2fc5828d`):
- 26 graphs, 25901 terms, coefficients up to 46 bits;
- three CRT primes on A|A(1,2), A|A(2,1), A|B, B|A, B|B(1,2) and B|B(2,1); every other graph two primes;
- every graph verified mod a fresh prime (the third or the fourth).

**Assembly.**

| Result | Hash or check |
|---|---|
| Σ₂₂ S mode | `6393c48d…` |
| Σ₂₂ Q 1/7 | `4702a12c…` |
| Σ₂₂ breakdown | `2a0a749a…` |
| Σ₂₂ qscan (plane zero at all 40 points) | `5ad30a6b…` |
| CJS S mode | `7f629e9f…` |
| CJS Q 1/7 | `bb995f39…` |

At the 40 scan points, Σ₁₁ (D5), Σ₁₂ (D6) and Σ₂₂ (D7) each vanish in the plane schemes, so the CJS combination vanishes there too.

| Quantity | ambient | regmut |
|---|---|---|
| Σ₁₁ (D5) | 1796910334π/301253676709147036875 | ½ ambient |
| Σ₁₂ (D6) | −9092451883π/301253676709147036875 | ½ ambient |
| Σ₂₂ (D7) | 1353808033153π/2108775736964029258125 | ½ ambient |
| CJS = 144(Σ₁₁ − Σ₁₂ + Σ₂₂) | 262994679296π/2693200174922131875 | ½ ambient |

(2108775736964029258125 = 7 × 301253676709147036875; the CJS value follows exactly from the three rows.)

**Cost** (THEORY-D7 §4).
- Per class: 0.12 to 1.3 s per point.
- Total: about 0.95 CPU-days, against a forecast of 0.91. The difference is the six third CRT primes.
- Speed-up over the reference evaluator: 17× to 50×.

## D7.2 details

- `d6_numer_p1p2_gauge2.json`: sha256 `492ef7f36c6980b3ab69bb41ab356de390282d3c5fdfd5a7246a878ecf6306f1`.
- Hashes: S `86b9d26c…`, Q `0929eee7…`, breakdown `530be4ca…`, qscan `9ff601b7…`.
- The generator, scripts and assembly are those of D6, run in the D6 work area. The results are in `work/D7/g2/`.

## Replays

**Sandbox.**
- `d7_p2p2.py` (validation, ALL AGREE);
- `d7_cjs_check.py` (ALL AGREE);
- `d7_equiv.py`;
- `d7_spot.py gauge1` on x|y, C|C(1,2), C|x, A|A(1,2) and B|C: ALL AGREE at a fresh prime.

**Device** (scratch copies outside `mnt`, each call under 45 s; the kernels compiled on the device with portable flags).
- `d7_dev_check.py`: fused = reference on A|B and C|A.
- `d7_assemble.py p2p2_gauge1 Q 1/7`: result hash 4702a12c…, identical; `d7_limits.py p2p2_gauge1`: identical JSON.
- `d7_cjs.py gauge1 S` and `Q_1o7`: hashes 7f629e9f… and bb995f39…, identical; `d7_limits.py cjs_gauge1`: identical JSON; `d7_cjs_groups.py`: the same group poles, summing to 0.
- `d7_spot.py gauge1 A|B`: fused = reference = stored polynomial at a fresh prime.
- D7.2: `d6_assemble.py p1p2_gauge2 Q 1/7` hash 0929eee7…, limits JSON identical, and `d6_spot.py p1p2 gauge2` on x|y, C|C(2,1) and A|A(1,2): ALL AGREE.

The generations were not re-run on the device (hours per graph).

## Files and hashes

All 97 files in `work/D7/` are listed in `work/D7/SHA256SUMS.txt` (sha256 db2e8dd714ec10ff7da6e59f7bec869008e8f9222b07c5d7c5d5986c41ce9346). `sha256sum -c` passes on the device. They comprise:
- `THEORY-D7.md`;
- `f/`: the D7 code, logs and results, the copied D4–D6 dependencies, and the checkpoint values `d7_vals_gauge1.tar`;
- `g2/`: the D7.2 results;
- `ckpt/`: the last checkpoint backup.

`work/ACTIONS-D.md` has a D7 addition, and `work/SHA256SUMS.txt` is updated.

**Compute used.** About 0.95 CPU-days for [P₂P₂] gauge1, about 0.1 for D7.2, and under 0.1 for development and validation. All of it ran in the sandbox on two processes, nothing heavy on the shared machine. The run stayed within the 1 CPU-day rule.
