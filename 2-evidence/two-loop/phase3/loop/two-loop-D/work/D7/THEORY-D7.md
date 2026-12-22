# THEORY-D7: the fused [P₂P₂] evaluator (route (a))

Track D, INSTR-D-0007, 21 Nov 2026. Status labels as before. Notation as in THEORY-D6 §4a:

  [P₂P₂] = Σ_{vertex terms} Σ_{t,u} c_t c_u Σ_{μνρσ} Σ_C ω_C τ_C(R_t g_R(x)^μ S_B^{νρ} g_L(y)^σ L_u) τ_C(R_u g_R(y)^ρ S_A^{σμ} g_L(x)^ν L_t).

Here (c_t, L_t, R_t) and (c_u, L_u, R_u) are the C-line term lists of D4/D5, in factor form: gammas Γ^a and slashes q̸. The reference evaluator `d6_p2p2.py` materialises the 11⁴ sandwiches and applies every factor to them. It equals 2^{1+n_C}·brute(a = 0, b = 1) (D6).

## 1. Absorbing H (derived)

For a Pauli-H vertex gamma (HΓ)^μ = Σ_a H_{μa}Γ^a:

  Σ_μ (HΓ)^μ ⊗ T^μ = Σ_a Γ^a ⊗ (Σ_μ H_{μa} T^μ).

So the H acts on the matching line index:

| Vertex gamma | Acts on |
|---|---|
| g_R(x) | second index of S_A |
| g_L(y) | first index of S_A |
| g_R(y) | second index of S_B |
| g_L(x) | first index of S_B |

All four sandwich gammas are then plain Γ.

## 2. Moving the C-line factors out of the sandwich (derived; exact identities)

Every factor f is a Clifford vector (Γ^a = e̸_a, or q̸), with f Γ^μ + Γ^μ f = 2f^μ in the Euclidean 11D Clifford algebra of `cliff11`. Hence:

  f₁⋯f_k Γ^μ = (−1)^k Γ^μ f₁⋯f_k + Σ_{j=1}^{k} 2(−1)^{k−j} f_j^μ f₁⋯f̂_j⋯f_k,
  Γ^σ g₁⋯g_m = (−1)^m g₁⋯g_m Γ^σ + Σ_{j=1}^{m} 2(−1)^{j−1} g_j^σ g₁⋯ĝ_j⋯g_m.

Applying these at the four slots (μ: B-left, σ: B-right, ρ: A-left, ν: A-right) writes every term as a sum of terms of one form. In each, a slot either keeps its sandwich gamma, or carries a vector w (f_j = e_a gives w^μ = δ_{aμ}; f_j = q̸ gives w^μ = q^μ). A vector-carrying slot contracts the matching index of the **other** line:

| Slot | Contracts |
|---|---|
| μ | S_A's second index |
| σ | S_A's first index |
| ρ | S_B's second index |
| ν | S_B's first index |

All remaining factors now act on the 121 τ-blocks of a line, or on 11 or 1 blocks after contraction, never on the 11⁴ sandwiches. Prefix and suffix products are shared: τ(B f₁⋯f_k) is built from τ(B f₁⋯f_{k−1}).

## 3. The kernel (checked, exact)

For each slot pattern (16 patterns: gamma or vector at μ, σ, ρ, ν) the remaining sum is

  K = Σ_{free slot indices} Σ_C ω_C τ_C(G_μ X^{νρ} G_σ) τ_C(G_ρ Y^{σμ} G_ν),   G = Γ^index or 1.

**Sandwich maps.** A sandwich is a signed permutation of the Clifford basis: τ_C(Γ^μ M Γ^σ) = i^{e} τ(M)_{π(C)}, with π and e from the D6 tables. The kernel `d7_fused.c` never forms the sandwiches. It gathers X and Y through the two maps.

**Weight classes.** ω_C depends on C only through its grade (λ by grade, s_C = (−1)^{k(k−1)/2}). The weight ω_C·i^{e_B+e_A} therefore takes 24 values. The exact integer dot products are accumulated per (class, point), in uint64 with flushes before 2⁶³, and reduced once per class.

**Batching.** All terms of a slot pattern, from all vertex terms and C-line term pairs, are batched in the innermost dimension (with the points of the batch).

**Bilinearity.** Terms that share an X (or a Y) are summed on the other side first. This does not shrink the all-gamma pattern, where every term has distinct X and Y.

**Validation (checked, exact, mod p).** The fused evaluator equals the reference (= brute) on the 4 reference graphs at 2 to 4 points each: A|B (2 kernel term pairs), x|y (60), A|C (12), C|x (48). That held for every code version, and the final code was re-validated (`d7_p2p2_validation.log`).

## 4. Cost

All timings were measured in the sandbox (Xeon at 2.1 GHz, 2 MB L2) with another job running on the second core (`d7_forecast2.py`). One representative graph was timed per cost class, at a 4-point batch of Gram-realised points. Each graph is charged two CRT primes plus 64 verification points.

| Version | gauge1 forecast |
|---|---|
| first (v3: batching, weight classes) | 1.97 CPU-days |
| C packing of the kernel inputs (cheap modular reduction); gamma contractions as index selections | 1.45 |
| software prefetch in the kernel (the gathers are irregular) | **0.91** (kernel alone: 0.33) |

Per class, final version (s/pt total, of which kernel):

| Class | Graphs | Gram points | s/pt (kernel) | Charged |
|---|---|---|---|---|
| A\|B type | 6 | 7330 | 0.123 (0.040) | 10906 s |
| A\|C, B\|C | 2 | 7330 | 0.238 (0.101) | 6995 s |
| C\|A, C\|B | 2 | 7330 | 0.183 (0.078) | 5389 s |
| C\|C | 2 | 7330 | 1.172 (0.363) | 34519 s |
| x\|A type | 8 | 1732 | 0.165 (0.079) | 4668 s |
| x\|C, y\|C | 2 | 1732 | 1.321 (0.515) | 9319 s |
| C\|x, C\|y | 2 | 1732 | 0.844 (0.345) | 5953 s |
| x\|y, y\|x | 2 | 300 | 0.722 (0.418) | 959 s |

The total is 78708 s. The reference evaluator needs 1.1 to 40 s/pt on the same graphs, so the fused evaluator is 17× to 50× faster.

Not included in the forecast:
- the adaptive third CRT prime, which [P₁P₂] needed on 3–4 cheap kite graphs (about +3%);
- the one-point reference pre-check per graph (≤ 40 s each).

## 5. Graph equivalences (checked at random points)

At 4 random Gram points mod p:
- [P₂P₂](A|C) = [P₂P₂](B|C);
- [P₂P₂](C|A) = [P₂P₂](C|B).

The stored [P₁P₂] gauge1 polynomials have the same property exactly. A generation can therefore compute one graph of each pair and verify the other against direct evaluations at 64 fresh points (the standard verification). This is **heuristic** until done that way.

## 6. Results (checked, exact)

Gauge1, through ε³, at ε = 1/7, and at 40 points ε = i/97:
- Σ₂₂: plane2 = plane10 = 0; ambient finite 1353808033153π/2108775736964029258125; regmut exactly ½ of ambient.
- CJS combination 144(Σ₁₁ − Σ₁₂ + Σ₂₂): plane2 = plane10 = 0; ambient finite 262994679296π/2693200174922131875; regmut exactly ½ of ambient.
- Group poles of the CJS combination: sunset −9.8·10⁻⁷, nested +2.0·10⁻⁶, same-line −3.2·10⁻⁶, kite +2.2·10⁻⁶. They are the same in all four schemes and sum exactly to 0.
- The stored polynomials satisfy [P₂P₂](A|C) = [P₂P₂](B|C) and [P₂P₂](C|A) = [P₂P₂](C|B) exactly.
