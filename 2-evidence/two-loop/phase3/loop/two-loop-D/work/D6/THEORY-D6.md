# THEORY-D6: Clifford-basis kernel, Gram-space interpolation, and the [P₂P₂] route

Track D, INSTR-D-0006, 20 Nov 2026. Status labels as in THEORY-D2 to D5: **proved**, **derived**, **checked (exact)**, **heuristic**, **open**. Notation as in THEORY-D5: P₁ block (μ,ν) = g_L^μ Y g_R^ν and P₂ block (μ,ν) = g_L^ν Y g_R^μ, with g ∈ {Γ, HΓ}. The C-line kernel is core = Σ_{t,u} c_t c_u tr[F₄(R_t S_B L_u) R_u S_A L_t].

## 1. τ-space (Clifford basis)

**Basis.** The basis is E_A = Γ^{a₁}⋯Γ^{a_k} for A ⊂ {0,…,10} with |A| ≤ 5. There are 1024 elements, and each is a monomial (Pauli-type) matrix. For a 32×32 matrix M, set τ_A(M) = tr(E_A M).

1. **Gamma actions are signed permutations** (proved; tables checked exactly in `d6_tau.py`, self-test hash in the log). Γ^μE_A = φ E_{i(μ,A)} with φ ∈ {±1, ±i}, so τ(MΓ^μ) and τ(Γ^μM) are signed permutations of τ(M). A slash q̸ is the q-weighted sum of 11 of them.
2. **The four-form kernel is diagonal.** F₄(E_A) = λ_A E_A, with λ by grade {330, 90, −6, −22, −6, 10}; E_A² = s_A = ±1. Hence
   tr[F₄(Z)W] = Σ_A ω_A τ_A(Z) τ_A(W), with ω_A = λ_A/(32 s_A).
   **Checked (exact)**: λ, F₄ diagonality on 147 elements, and the pairing identity at random matrices.
3. **Compiled kernels** (`d6_tauc.c`, int64 mod p < 2²¹, called via ctypes):
   - `gam1`: one Γ^μ;
   - `slash`: q̸, accumulated without reduction in four phase buckets, then reduced once per element;
   - `wdot`: the ω-weighted dot product, with a 128-bit accumulator.

   They are checked element by element against the numpy τ-engine (`Tau`), which is in turn checked against 32×32 matrix products.

**Bug found and fixed during validation.** When a C-line term had no factor on a side, the τ-vector reached `wdot` as float64 without a cast and was read as int64 bits. This gave wrong [P₁P₂] values on 4 of 8 test graphs. `TauC.core` now reduces and casts its inputs, and the C calls always receive int64 arrays. After the fix, τ equals numpy on 8/8 graphs.

## 2. [P₁P₂] in τ-space

The two orderings are those of THEORY-D5 §2:

- (P₁ₓ, P₂ᵧ) = Σ_{ρσ} core(S_A = g′_R^ρ bA_σ, S_B = aB_ρ g′_L^σ), with aB = 𝒥̃_{g_R(x)} S_B (free column) and bA = S_A 𝒥_{g_L(x)} (free row);
- (P₂ₓ, P₁ᵧ) = Σ_{mn} core(S_A = aA_m g_L^n, S_B = g_R^m bB_n).

The half-lines are computed exactly as in D5 (`half_row` / `half_col`, 352-dim propagation along the line). Only the 11 × 11 index expansion and the C-line kernel run in τ-space (`d6_fast.index_sum_tau`).

A variant that pre-applies one side's C-line factors to the 11 base vectors before the 121-fold expansion (`index_sum_tau2`) is exact: it equals the other forms on all test graphs. It was slower in practice, so it is not used.

**Validation (checked, exact, mod p).**

| Comparison | Result |
|---|---|
| `fast_p1p2_tau` vs D5 numpy `fast_p1p2` (itself equal to the 352-dim brute force on 13 graphs in D5), 8 graphs × 32 points | equal |
| The same, inside the generator: every one of the 26 (+14 mutation) graphs, 4 Gram points each, before generation | equal |

**Bare-line graphs (checked, exact).** For C|C(1,2) and C|C(2,1), with no RS insertion on either gravitino line, the stored gauge1 polynomials satisfy [P₁P₂] = 2[P₁P₁] exactly: the same support, ratio 2 for every coefficient. A fresh-point evaluation confirms it (`d6_p2p2_cc.py`). There, each crossed ordering equals the uncrossed one. [P₂P₂] is **not** proportional to [P₁P₁] on these graphs (generic ratios at fresh points), so the observation does not shortcut [P₂P₂].

## 3. Interpolation directly in the Gram variables

The stored numerators are polynomials in (u₁, u₂, x₁₁, x₁₂, x₂₁, x₂₂, c₁₁, c₁₂, c₂₂), with the spectator dependence only through the O(8) Gram entries c (THEORY-D4).

**Lower set and nodes.** The polynomial is interpolated on the weighted lower set |α| + 2|β| ≤ d:

| Degree d | Points (Gram lower set) | Points (9-variable simplex, D5) |
|---|---|---|
| 8 | 7330 | 24310 |
| 6 | 1732 | 5005 |
| 4 | 300 | 715 |

(The plan note NOTE-D-0006-1 said 3654 at d = 8; the correct number is 7330.) The nodes are 0, 1, 2, … on the explicit axes and on c₁₂, c₂₂, and the squares 1, 4, 9, … on c₁₁.

**Realisation mod p** (p ≡ 1 mod 4, i = √−1): s = √c₁₁, t₁ = c₁₂/s, r = c₂₂ − t₁², t₂ = (r+1)/2, t₃ = i(r−1)/2. The l₂ spectators sit in e₃, e₄, e₅.

**Interpolation.** Newton divided differences along every axis on the lower set, then Newton → monomial along every axis. Two passes are needed: interleaving the two steps per axis is wrong on a lower set; that was found and fixed.

**Verification, per graph** (mod a fresh prime, 64 points):
- 32 Gram-realised points;
- 32 D5-style points, with spectators (s; t₁, t₂) in e₃; e₃, e₄.

The second set tests the O(8)-invariance assumption itself.

**Checked (exact).** The generator `d6_gen.py` reproduces the stored D5 [P₁P₁] integer polynomials exactly (graphs x|y and C|x), and `d6_gram.py` reproduces four more mod p.

## 4. [P₂P₂]

**4a. Reference evaluator (checked, exact).** [P₂P₂] = Σ_{μνρσ} core(S_A = g_R(y)^ρ S_A^{σμ} g_L(x)^ν, S_B = g_R(x)^μ S_B^{νρ} g_L(y)^σ). Here the full lines S_A, S_B come from `line_full` and are transformed to τ-space (121 blocks), and the four-index sum is materialised (11⁴ × 1024 τ-vectors per point and side). `d6_p2p2.py` equals 2^{1+n_C} · brute(a = 0, b = 1) mod p on four graphs:

| Graph | Type |
|---|---|
| A\|B | no C insertion |
| x\|y | two Pauli-H vertices, 60 kernel term pairs |
| A\|C | one C insertion |
| C\|x | C insertion and vertex, 48 term pairs |

**Cost (measured under load).** About 0.6 s per point per C-kernel term pair. Over the 26 gauge1 graphs (pair counts 2 to 60, Gram points as in §3), that is about 2.7 × 10⁵ s per prime, so **about 23 CPU-days** for two primes plus verification (`d6_p2p2_cost.py`). This is far beyond the 1 CPU-day cap, so [P₂P₂] was **not generated**: **open**.

**4b. The crossing can be moved onto the form (checked, exact), but only a form-index C line profits.**

For Y of grade k, with e^μ⌟Z = ½(Γ^μZ − (−1)^j ZΓ^μ) for Z of grade j:

  Γ^ν Y Γ^μ = −Γ^μ Y Γ^ν − 2(−1)^k [Γ^μ (e^ν⌟Y) + (−1)^{k−1} (e^μ⌟Y) Γ^ν + 2 e^ν⌟(e^μ⌟Y) − δ^{μν} Y].

`d6_p2_normal.py` checks this for all μ, ν and k = 0…5, with integer forms and exact arithmetic. It is linear in each gamma, so it also holds with Γ → HΓ.

Read with the interior products acting **on the form**, every term on the right is uncrossed. Each vector index sits in one of three places:
- on a gamma adjacent to its own spinor (an effective line end, as in P₁);
- on the form (the C line);
- contracted with the other leg of the same vertex (δ^{μν}).

So P₂ = −P₁ + R, with R uncrossed in that sense.

**A trap (derived).** The D4/D5 C-line kernel represents Y ⊗ Y′ by Fierz term lists Σ c_t c_u (L_tΓ^BR_t) ⊗ (L_uΓ^BR_u). In that representation an interior product can only act as gamma multiplication, e^ν⌟Y = ½(Γ^νY − ŶΓ^ν), with Ŷ = Y for the total four-form. Substituting this gives R = P₁ + P₂ identically, so nothing is gained.

**What the identity needs.** Its use needs a C line that carries the form indices explicitly. In the three-form polarisation representation (as in `brute`, 165 polarisations, Y_c = Γ(q∧e_c)), the interior product gives

  e^ν⌟(q∧e_c) = q^ν e_c − q∧(e^ν⌟e_c),

that is, a momentum weight on the line end (uncrossed) or a polarisation-restricted index (ν ∈ c, three values per c).

Whether this beats the four-index route once the C-line insertions (H-vertices and Π chains, an n_c × n_c chain matrix) are included is **open**. The two candidate routes for the next session are:

- **(a)** a fused C kernel for the four-index contraction (no materialisation; the sandwiches as on-the-fly signed permutations), needing about a 20× gain to reach about 1 CPU-day;
- **(b)** the form-index C line for the R terms.

Both are validated against `d6_p2p2.py` and `brute`.
