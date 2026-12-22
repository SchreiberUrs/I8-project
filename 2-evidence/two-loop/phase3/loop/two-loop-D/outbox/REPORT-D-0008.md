# REPORT-D-0008 — CK route: b†, b² pole data, one-loop K-word orders

**Track:** D. **Instruction:** INSTR-D-0008.

**Arithmetic.**
- Primes: p₁ = 1048573; p₂ = 1048571 where stated.
- All arithmetic is exact mod p.
- Labels:
  - *proved*: argument given;
  - *checked*: exact evaluation at generic points, with the number of points and primes stated;
  - *heuristic*;
  - *open*.

**Scope.** This report follows NOTE-controller-D-0008-supplement (16:14Z): the CK route is stepped back from. I finished the two runs in progress and built neither the C kernel nor the ω-type machinery. Before the note arrived I had started an m = 7 t-scan at 16:10Z. It was not among the runs to finish, so I stopped it at 16:14Z without a result.

**Engine.**
- C's engine is used unchanged. The 44 copies are byte-identical to C's and A's originals:
  - location: `work/ck/two-loop-C/work`, `work/ck/two-loop-A/work`;
  - manifest: `work/ck/MANIFEST-C-copies.sha256`, sha256 `ac6a8c4c…`, recomputed on the device.
- Nothing inside C's folders was run or edited.
- **I found no bug in C's code.**

## Verdicts (first)

**D8.1 (b†): b ≠ b†, so O4 is not closed. The difference starts at r², is Q-closed through r², and is tangent: λγᵃδ₂ = 0.**
1. *Checked.* **At r¹** the N-part of CK's b is divergence-free: δ₁ = Σ_{ij} N^{ij}(c_ij) = 0.
   - Seeds 1, 2, 3 at p₁; seeds 1, 3 at p₂.
   - A second, independent method gives 0 as well (seeds 1, 2 at p₁; seed 1 at p₂).
   - Controls show that the method sees nonzero divergences, with the predicted values.
2. *Checked.* **At r²**, CK's b₂ = R^{XZ} D_X ω_Z has a nonzero cone divergence.
   - Weights: C's solved r² weights, whose ω-rows are tangent.
   - δ₂^X = div_cone(R^{X·}) has **all 32 components nonzero** (seeds 1, 2 at p₁; seed 1 at p₂). Two independent lifts agree.
   - So b − b† = ±δ₂·D + O(r³): one D, coefficients quadratic in r.
3. **b − b† is Q-closed through r², and δ₂ ∈ T_λ.**
   - *Checked:* Δ₁ = 0, and κ(δ₂) = 0.
   - *Checked:* the k-independent statement **λγᵃδ₂ = 0 for every a**, i.e. δ₂ ∈ T_λ. Points: the same three generic points and two primes, plus one contour-chart point and one generic-λ̄ point.
   - *Proved, given δ₁ = 0:* the unregulated measure is Q-invariant, so Q† = ±Q and {Q, b†} = □†= □. Hence {Q, b − b†} = 0. At r² this reads κ(δ₂) = k_a(λγᵃδ₂) = 0. The ω-rows of b₂ contain no momentum, so δ₂ is k-independent, and therefore λγᵃδ₂ = 0 for every a. The numerical check confirms this.
4. **Consequences.**
   - The Feynman rules see ½(b + b†) = b ∓ ½δ₂·D + O(r³).
   - K = b b†/□² equals b²/□² through r¹. Its r² correction b₀(δ₂·D) does not contribute to any ω-free saturated sector, because δ₂ ∈ T_λ = span(U); see D8.3.
   - Pole data: δ₂ has t-pole **2** on C's normal line, the same order as (b²)₁.
   - r³ (the b₃ ωω-terms) is **not done**.

**D8.2 (b² pole data): all checks pass. No alert.**
1. **(iv) Orders on C's normal line λ(t) = e₀ + t e₇** (pole orders in t at fixed s):
   - λ̄ = λ̄(s) = e₃₁ + s e₂₄ with s = 1, 2, 5; seeds 11, 12, 13; at s = 1 at both primes.
   - **(b²)₁ = rW·D has t-pole 2.** The expectation was at most 3.
   - (b³)₁ = b₀(b²)₁: the antisymmetric DD part V∧W has t-pole 3. The scalar part ½VgW is **identically zero**.
   - Calibration against C0004-poles: b₀ has pole 1, b₁ DD pole 2, b₁ N pole 1.
   - (b²)₀ = ½VgV = 0, replayed from C0005.
2. **(iii)** K̄b = 0 *(checked)* **structure by structure**: b₁ (DD and N), all five b₂ structures T₁…T₅, and b₃'s U₁, U₂, at two points. With generic r in place of λ̄ all are nonzero.
3. **(i)** (gλ)·V = κ(V) = −½k², a multiple of □. This holds at all 30 t-values for every seed, s and prime.
4. **(ii) at r¹** *(checked)*.
   - With b₀² = 0 it reduces to {q,(b³)₁} = κ(V)(b²)₁. This holds because κ(W) = 0 and {q, b₀} = κ(V), checked at all t on the line.
   - It also holds on C's on-shell superfield (C0005_bcheck), in the form q(D_VD_WU) − D_VD_W(qU) = κ(V)D_WU.
   - The superfield test is limited: there □ = 0, so both sides vanish. The left side cancels nontrivially, since D_WU ≠ 0 on all seven θ-subsets.
5. **(ii) at r², (b²)₂ and its orders: not done.** The r² composition is not built.
6. **My value:** (b²)₁ = rW·D with W = 2A_a gV + (u·∂_λ)V, all 32 components ≠ 0 at a generic point. It is reported without comparison with E's.

**D8.3 (one-loop K-words, orders): no family with m ≤ 6 reaches pinned t̄-order ≤ 0. No major news; no NOTE triggered.** The measured ω-free families follow the Λ-word pattern t̄ = 7 − m exactly: 2, 1, 0 at m = 5, 6, 7. So m = 7 is the first family that reaches t̄⁰, as Fable expected. Its value (D8.4) is not computed.
1. **Kinematics correction** (it affects how C's engine is used for K-words).
   - C's pentagon kinematics put **all five** lines on shell, so □_e = 0 and K = bb′/□_e² is undefined there.
   - I shifted the loop momentum by a null δ orthogonal to the other four lines. Externals and the four cut lines are unchanged, and k_e² ≠ 0.
   - Headline numbers are off shell. The on-shell runs give the same orders and are kept as a supplement.
2. **K-line** (b = CK; b′ = Berkovits–Guillen = Karlsson's b at r ≤ 1, as in C6.1).
   - b′₀ = b₀, so b₀b′₀ = b₀² = 0.
   - b′₁ ≠ b₁ as operators, but both have the same {q,b₁} *(checked)*.
   - At r¹, normal ordered into π-rows:
     K-line = r[V∧(A − A′)DDD + Y·D + (V·D)((u − u′)·∂_λ)], with Y = (A_a + A′_a)gV + (u·∂_λ)V *(proved: Wick reordering, ½g per ordered pair)*.
   - For b′ = b this is (b²)₁ = rW·D.
3. **ω-free families, measured:**

| family | content | t-order of S·F/det B | with legs (O(t⁵), heuristic) | pinned s-order, flat | pinned t̄-order (coordinate = flat + 6) | expected (Fable) |
|---|---|---|---|---|---|---|
| m = 3 | K-line D³ + 4 b₀ + 2 loop R₁ | **identically 0** (proved; checked at 6 samples) | — | — | — | — |
| m = 4 | m = 3 + one external R₁ | **0** (proved, same mechanism) | — | — | — | — |
| m = 5 | Y + 4 b₀ + 4 loop rows; n_act = 0 | −10 (s = 1, 2) | −5 | −4 (t₀ = 5, 7) | **2** | t ≥ −5, t̄ = 2 |
| m = 6 | the same + one external R₁ (vertex 1) | −11 (s = 1) | −6 | −5 (t₀ = 5, 7) | **1** | t ≥ −6, t̄ = 1 |
| m = 7 | the same + two external R₁ (vertices 1, 3) | not measured (scan stopped by the wind-down) | — | −6 (t₀ = 5; 28 points, fit degree (9,9), 3 checks) | **0** | t̄ = 0 |

   - **Calibration on the same pipeline:** C's own Λ-word m = 4 and E1 (m = 5) give flat −3 and −4, i.e. coordinate 3 and 2, as in the audit's table.
   - **Parity:** m = 5 with n_act = 0 is odd (L9) and has a vanishing θ-factor (p = 0). The m = 7 S-side is the loop part of Fable's (7,1) word; the regulator row is not included.
4. **b-choice independence of every ω-free saturated sector through r²** *(checked; the δ₂ part is proved)*.
   - Any column in T_λ makes the 32×32 determinant with the 23 U-columns vanish. So the b† correction b₀(δ₂·D) drops out of every ω-free saturated sector. This is proved, given δ₁ = 0 and span(U) = T_λ (both checked).
   - In C's engine the 23 zero-mode columns span exactly T_λ = {x : λγᵃx = 0}. *Checked:* rank 23, annihilated by every λγᵃ, at contour and generic λ̄.
   - (A − A′)_anti vanishes on Ann(T_λ): rank 0, against rank 4 for A.
   - *Proof that (A − A′)_anti vanishes on Ann(T_λ):*
     1. Ann(T_λ) = span{λγᵃ}.
     2. Both b₁'s solve the same r¹ equation with the same b₀, so Δb₁ = r(ΔA DD + Δu·∂_λ) is q-closed. Its D-vector is 2ΔA_a κ + Δu = 0, with κ = k_e λγᵉ. This was also checked (`d8_wcompare.qcompare`).
     3. ΔA is k-independent, so ΔA_a(λγᵉ) = −½Δu^{(e)} for each e.
     4. Δu = Σ Δc_ij γ^{ij}λ lies in T_λ, so (λγᶠ)·ΔA·(λγᵉ) = 0.
     5. In a saturated sector the D³ K-line pair is contracted with the 2-dim complement of the other 30 columns, which lies in Ann(U) = Ann(T_λ). So the pair contributes 0 for m = 3, for m = 4, and for any n_act.
   - A_a gV, A′_a gV and δ₂ all lie in T_λ.
   - Hence K = bb′, K = bb (= bb† at r ≤ 1, = b² at r¹), the mutated K (A′ → 2A′), and the b† correction b₀δ₂·D all give the **same** ω-free S-sides. Verified equal at m = 5 and m = 6, on and off shell.
   - **The b-choice can enter the one-loop cut only through ω-type K-line terms**, (V·D)((u − u′)·∂_λ) and higher. These are not computed.

**D8.4: above the gate (NOTE-D-0008-2). Not run.** Forecast: about 16 CPU-h per K-line placement with a leading-jet s-extraction, about 3.3 CPU-days for all placements, before the missing θ- and regulator-row machinery. The NOTE gives the best reduction: a C kernel, at least 20×. The cheaper decisive target is the ω-type K-word family: m = 5 for orders, m = 6–7 for values.

**D8.5: not done.**

## 0. Reading (D8.0)
- **Fable's REPORT-ck-measure:**
  - §2.3–2.4: capacity rules and choices O1–O12;
  - §3: L1–L11;
  - §4.2: K-words in evaluable form;
  - §6.3: counting;
  - D4–D6.
- **C's reports:**
  - C-0004 C4.1: CK's b verified; solved r² weights, with T₃ and T₅ sign-flipped relative to print; tangency of the combination;
  - C-0005 C5.2: (b²)₁;
  - C-0006 C6.1: BG = Karlsson at r¹, unique;
  - C-0010–C-0012 and NOTE-C-0012-1/-2: contour chart, normal pin, flat-versus-coordinate orders.
- **Audit:** AUDIT-C-contour, items 4, 5 and 7. Conventions used:
  - pinned coordinate order = flat order + 6 in the audit chart;
  - E₀ = [t⁻⁵ s⁰]G read before t⁴;
  - sector m carries t̄^{7−m} for Λ-words.

## 1. D8.1 — b versus b†
**Definition used.** For a tangent vector field v on the cone, (v·∂_λ)† = −v·∂_λ − div(v) with respect to the Spin-invariant top form [dλ]. So the "terms in which ∂_λ acts on coefficient functions" are δ_p = div of the ∂_λ-rows of b_p:
- r¹: b₁N = r u·∂_λ, with u = Σ c_ij w^ij and w^ij = γ^{ij}λ. The Lorentz fields are divergence-free, so δ₁ = Σ w^ij(c_ij).
- r²: b₂ = R^{XZ}D_Xω_Z, so δ₂^X = div(R^{X·}).

**Method 1 (r¹; `d8_bdagger.py`).**
- c_ij is extracted from C's K-tensor; check: Σ c_ij w^ij equals C's N-vector.
- Exact τ-derivatives: c(λ + τw) = N(τ)/η(τ)², with N quadratic. The fit is checked at a fourth point.
- Controls:
  - each of the three cyclic pieces of c is separately divergence-free (`d8_bdagger_ctrl.py`);
  - c·(a·λ) gives exactly a·v ≠ 0;
  - c·η gives exactly v(η) = 0 (`d8_bdagger_ctrl2.py`).

**Method 2 (general; `d8_div2.py`).**
- Lift v = Σ_{S} c_ij w^ij on a fixed set S of 23 pairs spanning T_λ.
- c = W_S[I,:]⁻¹ v[I]; then div v = Σ_S w^ij(c_ij), with exact derivatives: η³R is polynomial along λ + τy, fitted to degree 6 and checked at a seventh value.
- Validations, all passing:
  - Euler field: div = **16** for two lifts, which is the weight of the 11D [dλ] (23 − 7);
  - w^kl with (kl) ∉ S: 0;
  - (a·λ)w^kl: exactly a·γ^{kl}λ;
  - b₁'s N-vector: 0, which agrees with method 1;
  - a second random lift (S, I) reproduces δ₂.

**Results.**

| quantity | p₁ | p₂ |
|---|---|---|
| δ₁, method 1 | 0 (seeds 1, 2, 3) | 0 (seeds 1, 3) |
| δ₁, method 2 | 0 (seeds 1, 2) | 0 (seed 1) |
| δ₂ nonzero components | 32 (seeds 1, 2) | 32 (seed 1) |
| λγᵃδ₂ = 0, all a | yes (seeds 1, 2) | yes (seed 1) |
| δ₂ at a contour point (s = 2, t₀ = 5) and a generic-λ̄ point | 18 and 14 nonzero, ∈ T_λ, κ = 0 | — |

- t-pole of δ₂ on C's line (λ̄ = e₃₁ + e₂₄, seed 11): **order 2**. t¹⁰·δ₂ was interpolated on 30 values and verified on 4 more; a fresh lift was used at each t.

## 2. D8.2 — b² pole data
Scripts: `d8_bb_orders.py`, `d8_bb_orders_s.py`, `d8_kbar.py`, `d8_ii_superfield.py`, `repro_bb.py` (the last replays C0005-bb.json exactly).
- **Line.** λ(t) = e₀ + t e₇ with λ̄(s) = e₃₁ + s e₂₄, so η = 32ts.
- **Fit.** t⁸·f(t) is interpolated on 26 points and verified on 4 more.
- **t-orders** are the same for all of: s = 1 (seed 11 at p₁ and p₂; seed 12 at p₂), s = 2 (seeds 11, 12) and s = 5 (seed 13):

| object | V (b₀) | A (b₁ DD) | u (b₁ N) | W ((b²)₁) | V∧W ((b³)₁ DD) | VgW ((b³)₁ scalar) |
|---|---|---|---|---|---|---|
| t-order | −1 | −2 | −1 | **−2** | **−3** | identically 0 |

- κ(W) = 0 at every t.
- κ(V)/k² = −1/2 at every t.
- K̄b = 0: every listed structure vanishes with one slot equal to λ̄. The generic counts of nonzero entries are 440–1023 per matrix (32 for the N-vector).

## 3. D8.3 — one-loop K-words
**Scripts.**
- `d8_kword.py`: m = 3, plus `offshell()`;
- `d8_kword5.py`, `d8_kword6.py`, `d8_kword7.py`: m = 5, 6, 7;
- `d8_kword_zero.py`: m = 3 samples and mechanism;
- `d8_spanU.py`: T_λ tests;
- `d8_bprime.py`, `d8_wcompare.py`: b′ conventions;
- `d8_pincal.py`: calibration with C's Λ-words.

**Set-up and placement record.**
- Chain: C0008's chain b(k₀)V₄b(k₄)…V₀.
- Vertex placement: C0008's, with R on the external leg and on the loop leg. It is not symmetrized.
- K-line on the k₀ line (EPOS = 0) for the scans. The m = 3 zero is checked at all five positions.
- External R₁ at vertex 1 (m = 6), or vertices (1, 3) (m = 7). The functionals are C0012's (rng 4321).
- Normalization F(s)/det B, and the pin, are C0012's. The s-orders come from ratfit on s = 1…22 with 3 check points; for m = 7, on s = 1…28.
- Off-shell shift: DSEED = 2468, giving k_e² = 37705 on line k₀.
- **m = 3 samples:** S(BG) = 0 and S(same) = 0 at 6 samples. The mutated S is nonzero there (61469 … 619081).

**Not done:**
- ω-type families (the downstream ∂_λ, including on the legs);
- the actual θ-integrals and the regulator row;
- other vertex placements;
- t-scans at the second prime.

## 4. Replays
Replays run in a copy of `work/ck/two-loop-C/work` together with the `d8_*` scripts from `work/ck/scripts`, using `python3 -B`.
- Timings are for one core.
- `P20=1048571` selects the second prime. Set `OUT=…` so that the default output names are not overwritten.
- Results are in `work/ck/results`.

| command | output | time |
|---|---|---|
| `python3 -B repro_bb.py` | C0005-bb replay: True | 1 min |
| `python3 -B d8_bdagger.py 1 2` (`P20=1048571`: `1 3`), `d8_bdagger.py 3` | δ₁ | 1 min per point |
| `python3 -B d8_bdagger_ctrl.py 1`, `d8_bdagger_ctrl2.py 1` | controls | 3 min |
| `python3 -B d8_div2.py 1` (also seed 2; `P20=1048571` seed 1) | δ₂ + validations | 4 min |
| `python3 -B d8_bb_orders.py 11` (`P20=1048571`: `11 12`); `d8_bb_orders_s.py 2 11 12`; `d8_bb_orders_s.py 5 13` | (iv) | 5 s per seed |
| `python3 -B d8_kbar.py 1 2` | (iii) | 1 min |
| `python3 -B d8_ii_superfield.py 1` | (ii) at r¹ | 2 min |
| `python3 -B d8_bprime.py 1 2`; `d8_wcompare.py 1 2` | b′ | 1 min |
| `python3 -B d8_kword_zero.py` | m = 3 zero + mechanism | 20 s |
| `python3 -B d8_spanU.py 2 5` (`GENERIC=1`; `OFFSHELL=0`) | T_λ tests | 80 s |
| `python3 -B d8_kword5.py t 1 2`; `PIN=1 python3 -B d8_kword5.py s` | m = 5 | 7 min; 4 min |
| `python3 -B d8_kword6.py t 1`; `PIN=1 python3 -B d8_kword6.py s`; `python3 -B d8_kword6.py one` | m = 6 | 16 min; 15 min; 1 min |
| `PIN=1 python3 -B d8_kword7_svals.py 1 14` and `… 15 28` (two processes), then `python3 -B d8_kword7_sfit.py d8_kword7-svals-*.json` | m = 7 pinned | about 30 min each, at 2.1 min per s |
| `PIN=1 T0S=5 python3 -B d8_kword7.py s` | first m = 7 scan, 22 points: no fit within degree | 47 min |
| `PIN=1 python3 -B d8_pincal.py` | calibration | 4 min |
| `python3 -B d8_div2_orders.py 11` | δ₂ t-order | 40 min |

**Device replays** (the user's machine, in a scratch copy built from `work/ck`, with python-flint 0.9.0 installed there). Each reproduces the sandbox output exactly:
- `d8_bb_orders.py 11`;
- `d8_kword_zero.py`: all six samples, the mutated values and the Ann(U) ranks;
- `d8_bdagger.py 1`: δ₁ = 0;
- δ₂ at seed 1 (S1 lift): all 32 components equal, sha256 of the value list d805b6e5…;
- `PIN=1 d8_kword7_svals.py 28 28`: m = 7 value V(28) = 229363.

Hashes of all scripts, logs and JSON outputs are in `work/ck/SHA256SUMS-D8.txt` (sha256 766dab60…, 81 files).

## 5. Next-instruction draft
INSTR-D-0009 (park) is already issued, and I carry it out after this report. If the CK route is ever resumed, I would give myself:
1. **The ω-type K-word family at m = 6, then m = 7.**
   - The K-line term is r(V·D)((u − u′)·∂_λ), with ∂_λ acting downstream on every column, coefficient and leg (actual θ-integrals, C0009_e1 ivec).
   - It is the only place where b′ or b† can still enter the one-loop cut.
   - Price: about one working day to build (C's N/ω machinery plus θ-derivatives), then about 4 CPU-h with a C kernel for the saturated sums.
2. **b − b† at r³**: the b₃ ωω-terms. Also: whether δ₃ ∈ T_λ.
3. **(b²)₂ and (ii) at r².**
4. **A THEORY item:** why A_a gV ∈ T_λ. This would turn the b′-independence of the Y-column sectors from checked to proved.

## 6. State of track D (D1–D8): a source for writers

**Labels.**
- *proved*: an argument is given;
- *derived*: follows from stated identities;
- *checked (exact)*: exact rational, or mod-p with CRT and fresh-prime verification, at the stated points;
- *heuristic*;
- *open*.

Nothing in track D is externally audited.

**A. Plane prescription (two-normal / S3-type), D1–D7.**
1. *Proved (D1, conditional on P_int).* The plane prescription is a genuine weighted integral of the strict 11D integrand. The weight is [det Gram(P_W l₁, P_W l₂)]^(−ε), and it is GL(2, Z)- and H-shift invariant for N ≥ 2. The N = 1 continuation fails: heuristic in general, checked for the natural continuations.
2. *Checked (exact), toy models (D1).*
   - The 4D VVA triangle: the S3 recipe reproduces the ABJ anomaly from the residue remnant.
   - Two-loop QED₃: the Ward identity holds identically in ε at N = 2. It fails at N = 1 and in the ambient strict scheme.
3. *Proved, argument level (D2, Lemma P).* P_int follows from the strict classical master equation (S, S) = 0.
   - Checked at one loop in CJS: the graviton self-energy from the gravitino loop, plane = 0 identically in ε at N = 10 and N = 9. Ambient O(ε).
   - Flag (D3): Lemma P covers the strict action, not the matched-scheme S_D, for which ½(S_D, S_D) ≠ 0 (B-0003).
4. *Checked (exact), two loops in CJS (D3–D7).* Plane2 = plane10 = 0 in each of the following:
   - D3: the four-gravitino contact "glasses";
   - D4: the ghost-Pauli/three-form sector with an overall pole, gauge1 and gauge2;
   - D5: strict spectator directions;
   - the full CJS gravitino Pauli combination 144(Σ₁₁ − Σ₁₂ + Σ₂₂):
     - D5: [P₁P₁], gauge1 and gauge2;
     - D6: [P₁P₂], gauge1;
     - D7: [P₂P₂], gauge1, plus [P₁P₂] gauge2;
     - each zero holds through ε³, at ε = 1/7 and at 40 points ε = i/97.
   - In every case:
     - ambient strict fails by a finite local term, and the regulator mutation fails by exactly ½ of it (dimension mismatch);
     - the vertex mutations fail with a pole, and the non-gauge controls are nonzero;
     - group poles cancel only in the full sum, kites included.
   - "Identically in ε" is heuristic, since no degree bound is proved.
5. *Open (A).*
   - Σ₂₂ gauge2. This means the full gauge2 CJS combination; [P₁P₁] and [P₁P₂] gauge2 are done.
   - [P₂P₂] for the CJS mutation and non-gauge controls (about 1 CPU-day for the control).
   - The rigid-SUSY five- or six-wave identity in CJS (D2: no strict-CJS Feynman-rule engine).
   - The full (S, S) = 0 check of the CJS BV action at cubic and quartic order with antifields (D3).
6. *Route 2 (twist), D2–D3: undecided.*
   - Costello's Ω-background theory admits only coupling reparametrizations.
   - In RSW grading the leading component of tw(S₁) lies outside the perturbative lattice.
   - Q-exactness of the class itself (a Gelfand–Fuks computation) is open.

**B. CK route, D8.**
1. *Checked.* b ≠ b† for CK's b.
   - δ₁ = 0 at r¹.
   - δ₂ ≠ 0 at r² (32 components; 3 points, 2 primes).
   - b − b† is Q-closed through r², and λγᵃδ₂ = 0. The latter is *proved* given δ₁ = 0, from Q-invariance of the measure and k-independence of b₂'s ω-rows.
2. *Checked.* b² pole data on C's normal line:
   - (b²)₁ has t-pole 2; (b³)₁ has DD pole 3 and a zero scalar part;
   - K̄b = 0 structure by structure;
   - (gλ)·V = −½k²;
   - (ii) at r¹.
3. *Checked and proved.* One-loop K-word orders, ω-free:
   - m = 3, 4 vanish (proved);
   - m = 5, 6 measured at (t, t̄) = (−5, 2) and (−6, 1), on the 7 − m pattern;
   - every ω-free saturated sector is independent of Berkovits–Guillen's b and of b† through r² (span U = T_λ).
4. *Open, and not to be pursued per the controller.*
   - The ω-type K-word family. It is the only remaining place where the b-choice can enter the one-loop cut. Price: C's N/ω machinery plus θ-derivative integrals, about one working day, then about 4 CPU-h with a C kernel.
   - b − b† at r³; (b²)₂.
   - D8.4 (above the gate).
