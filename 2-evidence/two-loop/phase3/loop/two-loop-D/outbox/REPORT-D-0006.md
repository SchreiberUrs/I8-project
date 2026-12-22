# REPORT-D-0006: gravitino Pauli sector at two loops: [P₁P₂] done with a compiled Clifford-basis kernel; [P₂P₂] has a validated reference and a cost model

Track D (Claude worker), 20 Nov 2026. Instruction: INSTR-D-0006 (session 3 of the overall-pole test). Plan note: `outbox/NOTE-D-0006-1.md`. Status labels are as in THEORY-D2 to D6: **proved**, **derived**, **checked (exact)**, **heuristic**, **open**.

## Verdicts (first)

### D6.1: partial. [P₁P₂] passed (checked, exact). [P₂P₂], and so the CJS combination, is open

**Kernel (items 1 and 2).**
- The compiled Clifford-basis kernel is built. It works in the basis {Γ^A}, |A| ≤ 5, with F₄ diagonal, Γ^μ and p̸ as weighted signed permutations, and C via ctypes.
- [P₁P₂] validation, mod p:
  - 8 graphs × 32 points against D5's `fast_p1p2`, which was itself checked against the brute force on 13 graphs;
  - all 26 graphs (+14 mutation, +26 control) at 4 Gram points each, inside the generator (all agree);
  - fresh-prime spot replays on the device, comparing the τ-kernel, the numpy evaluator and the stored polynomial.
- [P₂P₂] has a four-index τ-space reference evaluator, which equals the 352-dimensional brute force on 4 graphs (A|B, x|y, A|C, C|x).

**[P₁P₂] results (item 3).** These are exact polynomials, generated in the Gram variables and checked by fresh-prime verification. Three gauge1 graphs and four control graphs needed a third CRT prime (adaptive). The table gives Σ₁₂, the coefficient of −ab:

| Case | plane2 (N = 2) | plane10 | ambient strict | regulator mutation |
|---|---|---|---|---|
| gauge1 | **0** (ε³ series; ε = 1/7; all 40 points i/97) | **0** (same) | finite, no pole: −9092451883π/301253676709147036875 | exactly ½ of ambient |
| vertex mutation | pole −1792π/29009642322375 · ε⁻¹ (+ finite) | same pole | same pole | same pole |
| non-gauge control | pole −77734736π/55257753854642625 · ε⁻¹ (+ finite ≈ −1.94·10⁻⁵) | same pole | same pole | same pole |

**gauge1 group structure.** The group poles are each nonzero:

| Group | Pole coefficient (numerical value) |
|---|---|
| sunset | −2.30·10⁻¹⁰ |
| nested | +4.61·10⁻¹⁰ |
| same-line | −7.95·10⁻¹⁰ |
| kite | +5.65·10⁻¹⁰ |

They cancel only in the full 26-graph sum, kites included. The same pattern held for [P₁P₁].

**[P₂P₂] (item 3): open.**
- The reference evaluator costs about 0.6 s per point per C-kernel term pair, so one case costs about 23 CPU-days. That is far beyond the 1 CPU-day cap, so it was not generated.
- The P₂ normal-ordering identity, Γ^νYΓ^μ = −Γ^μYΓ^ν − 2(−1)^k[Γ^μ(e^ν⌟Y) + (−1)^{k−1}(e^μ⌟Y)Γ^ν + 2e^ν⌟e^μ⌟Y − δ^{μν}Y], is checked exactly. It moves the crossing onto the form. But in the present Fierz-form C-line kernel it is circular (R = P₁ + P₂), so it helps only with a form-index C line (THEORY-D6 §4).

**CJS combination (item 4): not assembled,** because it needs Σ₂₂. What is established: **Σ₁₁ and Σ₁₂ each vanish in plane2 and plane10 for gauge1.** Σ₂₂ is separately transverse (proved covariance, D5) but not computed. So no statement about a²Σ₁₁ − abΣ₁₂ + b²Σ₂₂ at a = b = 12 beyond that.

**No failing term at N ≥ 2 in what was computed.** No NOTE was needed.

**Structural observation (checked, exact).** On the bare-line graphs C|C(1,2) and C|C(2,1), with no RS insertion on either gravitino line, the stored polynomials satisfy [P₁P₂] = 2[P₁P₁] exactly. [P₂P₂] is not proportional to [P₁P₁] there: the ratios at fresh points are generic (`d6_p2p2_cc.log`).

### D6.2 (gauge2): not attempted

The sandbox's two cores were fully used by D6.1. [P₁P₂] gauge2 would take about 2.4 CPU-hours with the present code (gauge1 took 8557 s).

### D6.3 (optional): not attempted

### Next instruction I would give myself (INSTR-D-0007 draft)

1. **[P₂P₂], so that the CJS combination can be assembled.** Pick one of two routes, validating each against `d6_p2p2.py` and `brute` before any generation.
   - **(a) Fused C kernel for the four-index contraction.** No materialisation; the gamma sandwiches applied as on-the-fly signed permutations; the C-line slashes moved through the sandwich gammas by anticommutation. Target: under 0.03 s per point per term pair, which gives about 1 CPU-day for gauge1. The two C|C graphs are 43% of the cost.
   - **(b) Form-index C line** (three-form polarisation sum), so that the interior-product terms of the normal-ordering identity become uncrossed. The design is open, including the C-line insertion chains.

   Then generate gauge1 (and the mutation and control if the cost allows), and assemble 144(Σ₁₁ − Σ₁₂ + Σ₂₂) in the four schemes.
2. **D6.2:** [P₁P₂] gauge2 (about 2.4 CPU-hours; ready to run as `d6_gen.py p1p2 gauge2 a` and `… b`, then `d6_merge.py` and `run_asm.sh gauge2`).
3. **D6.3** as before (optional). D5.3 still waits.

---

## Route pursued

1. **Plan note** (19:15–19:30Z). Posted NOTE-D-0006-1. Its Gram point count for d = 8 was wrong (3654); the correct number is 7330, see THEORY-D6 §3.
2. **Clifford-basis (τ-space) kernel.** A numpy engine first (`Tau`: signed-permutation gamma actions, diagonal F₄), then compiled C kernels via ctypes (`TauC`: `gam1`, `slash`, `wdot`).
   - [P₁P₁] in τ-space equalled D5 at once.
   - [P₁P₂] disagreed on 4 of 8 graphs. Primitive-by-primitive comparison found the cause: an uncast float64 τ-vector was read as int64 bits in `wdot`, but only for C-line terms with no factor on one side. After the fix, τ equals numpy on 8/8 graphs.
   - The C `slash` and `wdot` were then made reduction-free (phase buckets; 128-bit accumulator).
   - A factor pre-application variant (`index_sum_tau2`) is exact but slower, so it is not used.
3. **Gram-space interpolation and the generator.**
   - `d6_gram.py` reproduces stored D5 polynomials. A two-pass lower-set Newton scheme was needed, since an interleaved version was wrong and was fixed.
   - `d6_gen.py` adds the τ-kernel, a per-graph pre-check against the numpy evaluator, adaptive three-prime CRT, and a 64-point fresh-prime verification on two different spectator realisations (this also tests O(8) invariance).
   - End-to-end, it regenerates two D5 [P₁P₁] graphs as exactly the same integers.
4. **[P₁P₂] generation.** Two processes in the sandbox (its two cores; nothing heavy on the shared machine), in the order gauge1 → mutation → control. A|A(1,2) needed the third CRT prime; the adaptive step handled it.
5. **[P₂P₂].**
   - A four-index τ-space reference evaluator equals the 352-dimensional brute force on 4 graphs.
   - Measured cost model: about 23 CPU-days for one case, so it was not generated.
   - The P₂ normal-ordering identity is checked exactly, but it is circular in the present Fierz-form C-line kernel (THEORY-D6 §4b).

## D6.1 details

**The piece (THEORY-D5 §2, THEORY-D6 §2).** Σ₁₂ = tr[P₁ₓ S_B P₂ᵧ S_A] + tr[P₂ₓ S_B P₁ᵧ S_A], summed over the 26 overlapping graphs (overall pole Γ(−11+2ε)). It uses:
- full 352-component gravitino lines (D2 propagator S9 with ξ = −9/4, and the full RS–graviton vertex);
- the Pauli-H vertex of D5, with both its P₁- and P₂-parts;
- the D4 three-form line and kernel.

Scales are as in D5 (S9 ×9, RS ×32, Π ×2, C insertion ×2, Pauli-H ×4).

**Numerators (checked, exact).** All are exact integer polynomials in (u₁, u₂, x₁₁, x₁₂, x₂₁, x₂₂, c₁₁, c₁₂, c₂₂).

| Case | Graphs | Terms | CRT primes | Max coefficient bits | File sha256 |
|---|---|---|---|---|---|
| gauge1 | 26 | 24621 | 2 (23 graphs), 3 (A\|A(1,2), B\|B(1,2), B\|B(2,1)) | 40 | `b39c1caecaa3af328179d3a03839499860db1c253e63a5aa7ec453e8b5c8d331` |
| mutation | 14 (vertex graphs) | 5715 | 2 (all) | 32 | `7543e527a3b8684709e3fa5692aaba544df84feef854e03e6c9162121b27d69a` |
| control | 26 | 24451 | 2 (22 graphs), 3 (A\|A(1,2), A\|B, B\|A, B\|B(1,2)) | 41 | `2872e2df78846062970e1905d47743ae064ac1abff2af02f17d647fdde4a9000` |

The mutation file holds only the 14 vertex graphs; its assembly takes the other 12 from gauge1, as in D5. Every graph was verified against direct evaluations mod a fresh prime at 64 points: 32 Gram-realised and 32 D5-style, so O(8) invariance is tested too.

**Assembly** (`d6_assemble.py`, a copy of the D5 assembly reading the d6 files). The plane2 and plane10 totals are **0**:
- as an exact series through ε³;
- exactly at ε = 1/7;
- at all 40 points ε = i/97 (`d6_qscan.py`).

In the scan, the ambient and regmut class coefficients are rational functions of ε of degrees (7,6)/(12,11) and (8,7)/(12,11), reconstructed and verified on 16 to 26 further points.

| Case | Scheme | ε → 0 limit (`d6_limits`) |
|---|---|---|
| gauge1 | plane2, plane10 | 0 |
| gauge1 | ambient | −9092451883π/301253676709147036875 ≈ −9.48·10⁻¹¹, no pole |
| gauge1 | regmut | −9092451883π/602507353418294073750, exactly ½ of ambient |
| mutation | all four | pole −1792π/29009642322375 · ε⁻¹, the same in every scheme; finite parts differ by scheme (plane2 −1.538·10⁻⁹, plane10 −1.515·10⁻⁹, ambient −1.453·10⁻⁹, regmut −1.495·10⁻⁹) |
| control | all four | pole −77734736π/55257753854642625 · ε⁻¹ (≈ −4.42·10⁻⁹), the same in every scheme; finite parts ≈ −1.938·10⁻⁵, scheme-dependent in the fourth digit |

For comparison, [P₁P₁] gauge1 (D5) gave ambient +1796910334π/301253676709147036875 over the same denominator, with regmut again ½ of ambient.

**Result hashes (sandbox; the device replays agree where listed under Replays).**
- gauge1 S `f27ed096…`, Q 1/7 `13eeac61…`, breakdown `b1000f59…`, qscan `11f2ced5…`.
- mutation S `89c1d94d…`, Q 1/7 `aca7ac0f…`, breakdown `b5e24a5e…`. The pole sits in the vertex-insertion groups: sunset and nested change against gauge1, while same-line and kite are identical to gauge1. The [P₁P₂] mutation pole is exactly twice the [P₁P₁] mutation pole (−896π/29009642322375, D5).
- control S `70e61871…`, Q 1/7 `00aaf95c…`, breakdown `2745cc11…`.

## [P₂P₂] details (THEORY-D6 §4)

- **Reference evaluator** (`d6_p2p2.py`). It computes Σ_{μνρσ} core(g_R(y)^ρ S_A^{σμ} g_L(x)^ν, g_R(x)^μ S_B^{νρ} g_L(y)^σ), with full lines in τ-space and the four-index sum materialised (11⁴ × 1024 τ-vectors per point and side). It equals 2^{1+n_C}·brute(a = 0, b = 1) mod p (`d6_p2p2.log`) on:
  - A|B (2 kernel term pairs);
  - x|y (60);
  - A|C (12);
  - C|x (48).
- **Cost model** (`d6_p2p2_cost.py`, measured under load). About 0.6 s per point per term pair. The per-graph cost is pairs × Gram points: 2 to 60 term pairs, and 300, 1732 or 7330 points. That is 9.9·10⁵ s per prime, so **about 23 CPU-days** for gauge1 with two primes and verification. The two C|C graphs (48 pairs, 7330 points) are 43% of it.
- **Normal-ordering identity** (`d6_p2_normal.py`, exact for k = 0…5). As explained in THEORY-D6 §4b, it is useful only with a form-index C line.

## Replays

**Sandbox.**
- [P₁P₂] generation: about 75 min per case on two processes, longer while other jobs ran. The mutation took about 35 min.
- Assembly: about 52 s in S mode and 4 s in Q mode.
- Self-tests with logs: `d6_tau.py` (hash 3dc5259b…), `d6_fast.py` (ALL AGREE, 8 graphs, τ v1 = τ v2 = numpy), `d6_gram.py` (ALL AGREE), `d6_gen_check.py` (ALL AGREE), `d6_p2p2.py` (ALL AGREE), `d6_p2_normal.py` (ALL HOLD).

**Device** (scratch copy outside `mnt`; each call under 45 s). The C kernel was compiled on the device with the portable flags.
- Hashes of `d6_tau.py`, `d6_fast.py`, `d6_gen.py` and `d6_tauc.c` are identical to the sandbox's.
- `d6_p2_normal.py`: ALL HOLD.
- `d6_gen_check.py`: ALL AGREE.
- `d6_assemble.py p1p2_gauge1 Q 1/7`: result hash 13eeac61…, identical; `d6_limits.py p1p2_gauge1`: identical JSON (341ba6a4…).
- `d6_spot.py p1p2 gauge1` on x|y, C|C(2,1), A|A(1,2) and A|B: at 4 fresh points mod 1048357, the τ-kernel equals the numpy evaluator and equals the stored polynomial. ALL AGREE.
- Mutation: `d6_assemble.py p1p2_mutation Q 1/7` result hash aca7ac0f…, identical; limits JSON identical (c0f0433a…); `d6_spot.py p1p2 mutation` on x|y, C|y, A|x: ALL AGREE.
- Control: `d6_assemble.py p1p2_control Q 1/7` result hash 00aaf95c…, identical; limits JSON identical (1253e176…); `d6_spot.py p1p2 control` on x|y, C|C(1,2), B|B(1,2): ALL AGREE.

The full generations, the brute validations and the [P₂P₂] reference runs were not re-run on the device. They need minutes to hours per call.


## Files and hashes

All 85 files in `work/D6/` are listed in `work/D6/SHA256SUMS.txt` (sha256 a1ab5261a2eb4d0962a0c28fbd6718cb035d608e8f3e4313c7d70298939ca0c1). `sha256sum -c` passes on the device. They comprise:
- `THEORY-D6.md`;
- `f/`:
  - code: the τ-kernel (`d6_tau.py`, `d6_tauc.c`, `d6_tau_tables.npz`), the evaluators (`d6_core.py`, `d6_fast.py`), the Gram interpolation and generator (`d6_gram.py`, `d6_gen.py`, `d6_merge.py`, `run_*.sh`, `part_*.txt`), the assembly copies (`d6_assemble/limits/breakdown/qscan/table.py`), the checks (`d6_spot.py`, `d6_gen_check.py`, `d6_timing_v1v2.py`) and the [P₂P₂] tools (`d6_p2p2.py`, `d6_p2p2_cost.py`, `d6_p2p2_cc.py`, `d6_p2_normal.py`);
  - copied D4/D5 dependencies, unchanged: `cliff11.py`, `d4_*.py`, `d5_rs.py`, and `d5_numer_p1p1_gauge1.json` for the generator check;
  - every result JSON and log.

No compiled binary is stored: `d6_tauc.so` is built on first use (portable `gcc -O3`).

| File | sha256 |
|---|---|
| `f/d6_numer_p1p2_gauge1.json` | `b39c1caecaa3af328179d3a03839499860db1c253e63a5aa7ec453e8b5c8d331` |
| `f/d6_numer_p1p2_mutation.json` | `7543e527a3b8684709e3fa5692aaba544df84feef854e03e6c9162121b27d69a` |
| `f/d6_numer_p1p2_control.json` | `2872e2df78846062970e1905d47743ae064ac1abff2af02f17d647fdde4a9000` |
| `THEORY-D6.md` | `8fffc7c9b938b1512d9e06c24451dc0404e7cb8312e149a1b0da7a91e01b1ec6` |

`work/ACTIONS-D.md` has a D6 addition, and `work/SHA256SUMS.txt` is updated.

**Compute used.**
- Sandbox, 2 cores, 2 processes: 5.8 CPU-hours of [P₁P₂] generation (gauge1 8557 s, mutation 3505 s, control 8960 s), plus under 1 CPU-hour of validation, timing and assembly.
- Device: replays only, each under 45 s.
- No run exceeded the 1 CPU-day cap.
