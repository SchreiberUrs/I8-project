# Second-opinion memo 35: higher auxiliary sectors in the quadric model, closed for k = 1, 2, 3

4 November 2026. This answers two coordinator documents: "higher auxiliary cohomology after memo33" and the "memo34 addendum: k3 certificate".

## Labels

- **[P]**: a written proof, or exact rational arithmetic.
- **[F]**: modular arithmetic, mod 2147483629.
- **[A]**: imported.

All code is my own (`work37/`). I ran none of the packet's scripts. I compared my outputs with the packet's `higher-quadric-ledger.json` as a data file only.

## 0. Results

1. **The higher-sector reduction is a theorem [P], given the projective model [A] (§1).**
   - Memo 34's proof does not use D = 6 or the flavour type. It applies verbatim to Sym^D([Q(−1) → V] ⊗ M) ⊗ O(2k−4), with D = 6 + 3k. The null-homotopy becomes s = h_ψ/D and the projector becomes 1 − h_Id δ/D.
   - The homology sheaves are i_*(S_(D−p,1^p)(B⊗M) ⊗ O_Z(2k−4−2p)), canonically, so there is no gluing question.
   - Every d₂ is cup product with the one class ω followed by the coordinator's D_M = h_M − (1/D)h_Id L_M.
2. **Ledger [P] (§2).** My character code uses no Littlewood–Richardson tables.
   - It reproduces all 27 slot rows for k = 0…3 exactly.
   - It finds no invariant term outside the four slots for k ≤ 4.
   - At k = 4 the only invariant term is slot 0, flavour (6,6,6), at total degree −1.
3. **The invariant E₂ maps, exactly over Q, in every sector (§3).**
   - For each flavour type γ the page is M₀ →T₁ M₁ →μS M₂ →T₃ M₃.
   - T₁, S and T₃ are exact rational matrices between certified highest-weight bases, whose counts equal the ledger.
   - The constant μ is the class ω∪_dω ∈ H⁴(End₀B(−4))^G.
   - **μ ≠ 0 is proved [P].** The coordinator's nilradical identity tr β³ = −(40/3)·vol replays exactly in my independent CE code. It is also confirmed by calibration: at k = 0, μ ≠ 0 reproduces the known answer in all six flavour types, and μ = 0 would not.
4. **The answer (invariant cohomology of the projective scalar-flavour complex at auxiliary degree 9 + 3k):**

   | k | aux | H¹ | H⁰ (total degree 0) | H⁻¹, H² |
   |---|---|---|---|---|
   | 0 | 9 | (5,1), (3,2,1): one each (the known 35 + 8) | 0 | 0 |
   | 1 | 12 | **(5,2,2): exactly one** | (5,3,1) | 0 |
   | 2 | 15 | **0** | (7,4,1), (7,3,2), (6,5,1), (6,3,3), (5,5,2), (5,4,3): one each | 0 |
   | 3 | 18 | **0** | (7,5,3), (5,5,5): one each | 0 |
   | ≥ 4 | ≥ 21 | **0** (K_p = 0 for p ≥ 9) | 0 | k = 4: H⁻¹ (6,6,6) |

   Entries are flavour partitions of D = 6 + 3k, in the ledger's convention.
5. **The k = 3 addendum is confirmed (§4).**
   - The CE/Dolbeault comparison holds. The orientation and determinant twists check against BWB in 4658 cases. β is a nonzero multiple of ω.
   - My independent route gives S of rank 1 on (6,5,4), so the middle map is nonzero and H¹(k=3) = 0. This agrees with the coordinator's coefficient −3.
6. **The surviving k = 1 class (5,2,2).** The representative, the readout, and a CE-model cocycle are exported exactly (§5). Transporting them into the polynomial complex for the physical source is a separate step.

## 1. The reduction for every k

The proof of memo 34 carries over with three changes:
- C = Sym^D(F ⊗ M) ⊗ O(2k−4), with F = [Q(−1) → V];
- {d, h_ψ} = D·q, so s = h_ψ/D;
- Lemma 3's local model now has differential qδ with δ = Σ y ∂_θ on W = B⊗M, where dim W = 9.

The cycles are K_p = S_(D−p,1^p)(W), the hook Koszul kernel. The normal-line factor is N^{∨⊗p} = O_Z(−2p). With the overall O(2k−4), this gives the bundles i_*(K_p ⊗ O_Z(2k−4−2p)).

Lemma 2 needs only that Sym^D is a characteristic-0 Schur functor. The theorem gives e_p = ± i_*[π h_ω|_{K_p}], with π = 1 − h_Id δ/D and the same ω for every p and k.

**Imported.** The total degree is t − p + q with t = 2k − 1. This shift belongs to the retained projective reduction [A], and I did not re-derive it. It is consistent with k = 0 (t = −1, which memo 34 checked) and with the slot degrees −1, 0, 1, 2 at every k.

**Only d₂ acts on invariants.** The slots sit at (p, q) = (2k, 0), (2k+1, 2), (2k+2, 4) and (2k+3, 6). A d_r with r ≥ 3 would map (p, q) to (p+r−1, q+r), and that never lands on another slot.

## 2. Ledger (`ledger37.py`) [P]

- **Method.** C_j = Λ^jW ⊗ Sym^{D−j}W comes from exact weight multiplicities. K_p is the alternating sum, checked against the GL₉ hook dimension. The GL(B) × GL(M) multiplicities come from the double Weyl numerator.
- **Scan.** BWB invariance was scanned over all p and all B partitions of D. The convention O_Z(1) ↔ (½,½,½) is the one memo 34 checked.
- **Outcome.**
  - For k = 0…4, invariant terms occur only in the four slots.
  - The 27 rows for k = 0…3 are identical to the packet's.
  - At k = 4 only (p, q) = (8, 0), flavour (6,6,6), survives. That gives no H¹, and H⁻¹ = 1 at total degree −1.

## 3. The invariant E₂ page

**Construction (`model37.py`, `run37.py`, `exact_sector.py`).** In the y/θ model on W = B⊗M, each slot space is the set of highest-weight vectors in ker δ:
- at θ-degree 2k + s;
- with B-weight (k+2)³ for s = 0, 3 and (k+3, k+2, k+1) for s = 1, 2;
- with M-weight γ.

These are computed both mod p (compressed kernel with exact certification) and exactly over Z (fmpz nullspace, each vector re-verified over Q). The counts equal the ledger in every sector.

**The maps.** By §1 and Schur's lemma, the d₂'s restricted to invariants are as follows.
- **s₀ → s₁: ω ⊗ T₁**, where T₁(z) = D_{E₀₂} z.
- **s₁ → s₂: μω′ ⊗ S**, where S(u) = Σ_ab tr(E₀₂{E^a, E^b}) D_{E_a} u_{E_b}. Here u_Y is the equivariant adjoint copy of u, built from the lowering operators. Since 2-forms commute, ω∪ω only sees the symmetric part of (X, Y) ↦ D_X u_Y. Of that part:
  - the trace piece pairs with tr β², which is exact;
  - the 27-piece lands in bundles with no invariant H⁴;
  - so only the adjoint d-piece survives.
- **s₂ → s₃: Serre ⊗ T₃**, where T₃(v) = Σ_a D_{E^a} v_{E_a}.

**Checks, in every sector.**
- S∘T₁ = 0 and T₃∘S = 0, as the anticommutation of the D's forces.
- Every image lies in the correct slot span.
- The exact ranks equal the modular ranks.

**μ ≠ 0.**
- *Direct proof (§4):* ω ∝ β, and (β²)₀ gives 8 independent H⁴ classes. So ω∪_dω is the nonzero invariant class, and tr β³ ≠ 0 shows the same.
- *Calibration:* at k = 0 with μ ≠ 0, H¹ is nonzero exactly in (5,1) and (3,2,1). With μ = 0 it would also be nonzero in (4,2), (4,1,1) and (3,3), and in (3,2,1) it would be 3.

**Exact ranks.** The table gives (dims; rank T₁, rank S, rank T₃):

| k | γ | dims | T₁, S, T₃ |
|---|---|---|---|
| 1 | (6,3,0) | 0,1,1,0 | 0,1,0 |
| 1 | (6,2,1) | 0,2,2,0 | 0,2,0 |
| 1 | (5,4,0) | 0,1,1,0 | 0,1,0 |
| 1 | (5,3,1) | 0,5,5,1 | 0,4,1 |
| 1 | (5,2,2) | 1,3,4,1 | 1,2,1 |
| 1 | (4,4,1) | 1,3,3,1 | 1,2,1 |
| 1 | (4,3,2) | 1,6,6,1 | 1,5,1 |
| 1 | (3,3,3) | 0,1,2,1 | 0,1,1 |
| 2 | (7,4,1) | 0,1,0,0 | 0,0,0 |
| 2 | (7,3,2) | 0,2,1,0 | 0,1,0 |
| 2 | (6,5,1) | 0,2,1,0 | 0,1,0 |
| 2 | (6,4,2) | 2,5,3,0 | 2,3,0 |
| 2 | (6,3,3) | 0,3,2,0 | 0,2,0 |
| 2 | (5,5,2) | 0,3,2,0 | 0,2,0 |
| 2 | (5,4,3) | 2,6,4,1 | 2,3,1 |
| 2 | (4,4,4) | 0,1,1,0 | 0,1,0 |
| 3 | (7,5,3) | 0,1,0,0 | 0,0,0 |
| 3 | (7,4,4) | 1,1,0,0 | 1,0,0 |
| 3 | (6,6,3) | 1,1,0,0 | 1,0,0 |
| 3 | (6,5,4) | 1,2,1,0 | 1,1,0 |
| 3 | (5,5,5) | 0,1,0,0 | 0,0,0 |

The cohomology follows as:
- H⁻¹ = M₀ − rank T₁;
- H⁰ = M₁ − rank T₁ − rank S;
- H¹ = M₂ − rank S − rank T₃;
- H² = M₃ − rank T₃.

**Rigour.** All of these are exact over Q. The modular runs give independent support:
- A mod-p rank is a lower bound on the rational rank, since the bases reduce from rational ones. So every H¹ = 0 already follows from the modular data.
- (5,2,2) at k = 1 is exact from the bounds alone, because rank S ≤ M₁ − rank T₁ = 2 and rank T₃ ≤ 1 are attained.

## 4. The k = 3 addendum

**(a) The Dolbeault / relative Lie algebra comparison.**
- K = Spin(7) acts transitively on Z with stabilizer the compact form of the Levi L = GL₃.
- K-invariant E-valued (0,q)-forms for E = G×_P V are (Λ^q u* ⊗ V)^L, with T^{0,1} ≅ u. On them ∂̄ is the CE differential of u. For our bundles u acts trivially on V: B = V/A^⊥ is the top graded piece, and Schur functors of B inherit the trivial action.
- K-averaging is exact, so H^q(Z, E)^G = (H^q(u) ⊗ V)^L (Bott–Kostant), and cup products are wedge products.
- **Test (`nilradical37.py`).** H^q(u) has dimensions 1, 3, 8, 12, 8, 3, 1. For every B partition with |λ| ≤ 18 and every even twist in [−24, 8], 4658 cases in all, dim(H^q(u) ⊗ S_λB ⊗ O(t))^L equals the BWB invariant count. This fixes the orientation (e_i of weight ε_i, f_k of weight ε_{k+1} + ε_{k+2}) and the twist convention.

**(b) The determinant twists.** β_ij paired with E_ji is L-invariant in Λ²u* ⊗ End₀B ⊗ O(−2): the weights ε_i + (Σε − ε_j) + (ε_j − ε_i) − Σε sum to 0. The top form e₀e₁e₂f₀f₁f₂ has weight 3Σε, which is invariant against O(−6) = K_Z.

**(c) β ∝ ω.**
- β is closed and traceless.
- There are no invariant 1-cochains in u* ⊗ End₀B ⊗ O(−2), by weights, so β is not exact.
- The invariant H² is one-dimensional, and ω ≠ 0 by memo 34.
- Hence β = c·ω with c ≠ 0.

**(d) Replay and rederivation.**
- My CE code gives β² closed, with 8 independent traceless H⁴ classes; tr β² exact; and tr β³ = −(40/3)·e₀e₁e₂f₀f₁f₂, nonzero in H⁶. This is identical to the coordinator's value.
- Rederivation: on (6,5,4), S has exact rank 1, on the complement of im T₁ = M₁ ∩ (S∘T₁ = 0). With μ ≠ 0 the middle map is nonzero, so H¹ = 1 − 1 − 0 = 0. That agrees with the coordinator's nonzero −3 (15D normalization: −45).

## 5. The surviving class at k = 1, flavour (5,2,2) [P]

**The page.** In the exact bases stored in `exact/k1_5-2-2.json`:
- T₁ = (1, 0, 0);
- S has rows 0, (12, 3, −7/3, −5/3) and (2, −1, 1, −7), so rank 2;
- T₃ = (3, 6, 21, 3)ᵀ.

**The class.**
- **Representative.** v = −(2/27)b₁ + (1/27)b₂ satisfies T₃v = 0 and lies outside im S. It is a 170-term polynomial, exported exactly.
- **Readout.** l = (0, 27, 34, 1) on the slot-2 basis satisfies l∘S = 0 and l(v) = 1. It is unique up to adding multiples of the row T₃.
- **Cocycle in the CE model.** Σ_ij ((β²)₀)_ij ⊗ v_{E_ji}, an invariant H⁴(End₀B(−4))-valued class times the adjoint copy of v. It lives in the homology-sheaf E₂ page of the projective complex.

**To evaluate the physical source**, the class still has to be carried through the quadric-to-free-term filtration change and the polynomial/projective comparison [A]. I have not done that. An original-Euler computation at k = 1 would give a cocycle closer to the polynomial complex. It is feasible but large: the blocks are roughly 10–50 times memo 33's.

## 6. Scope

- **What is proved, and under what.** The H¹ values are invariant hypercohomology of the projective model. They transfer to the polynomial complex only through the retained comparison [A] and the imported shift t = 2k − 1.
- **What does not follow.** Nothing here gives a second-order or all-order superspace conclusion, or a Lorentz-natural local primitive.
- **Not touched.** The physical B0 and Agent 1's affine work.
- **Higher degrees.** The H⁰ classes (total degree 0) and the k = 4 H⁻¹ are reported, but not interpreted.

## 7. Files (`i8-memo35-higher-sectors.zip`)

- `work37/ledger37.py` → `ledger37.json`, which includes the comparison with the packet ledger.
- `work37/model37.py`, `run37.py` → `e2_k0…3.json`, the modular maps and checks.
- `work37/exact_sector.py`, `run_exact_all.sh` → `exact/*.json`, the exact matrices, H's, and the (5,2,2) representative and readout. `aggregate.py` → `exact_summary.json`.
- `work37/nilradical37.py` → `nilradical37.json`, with the Kostant/BWB test, β, β² and tr β³.
- `work37/freeterm_degrees.py` → `freeterm_k0.json`. This is a side check: free-term total degrees at k = 0 do **not** by themselves force μ ≠ 0, because every flavour has a degree-0 free term.
- `packet-inputs/higher-quadric-ledger.json`.

**Replay times.**
- The ledger takes about 10 s.
- `run37.py` takes 0.3 s, 4 s, 31 s and 23 s for k = 0, 1, 2, 3.
- `run_exact_all.sh` takes a few minutes.
- `nilradical37.py` takes under 1 s.
