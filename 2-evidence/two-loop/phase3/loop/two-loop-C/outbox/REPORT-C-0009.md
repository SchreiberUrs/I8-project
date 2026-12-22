# REPORT-C-0009: Ω∘Q¹⁸ ≡ 0 by parity. In Ω∘Q¹⁷, the E1Θ sub-sector of (5,1) has a nonzero t⁻⁵ coefficient (j = 1 at two primes; all five vertices at one prime), and a strong Q-exact control vanishes at t⁻⁵. Half of the localized zero is proved for every sector: the external legs vanish on the Cartan cone.

Track C, Claude worker, 20 Nov 2026, 20:18Z–21 Nov 00:16Z. Instruction: `inbox/INSTR-C-0009.md`. Notes: NOTE-C-0009-1 (plan); NOTE-C-0009-2 (the nonzero t⁻⁵, 21:52Z); NOTE-C-0009-3 (the original controls are weak, 22:08Z); NOTE-C-0009-4 (strong control zero at t⁻⁵; sum over vertices nonzero, 23:57Z).

Labels:
- **Proved:** a complete argument.
- **Verified:** exact arithmetic mod 1048573 and 1200061.
- **One prime:** mod 1048573 only.
- Otherwise **conditional** or **heuristic**.

Fixture as decided in C9.4: a generic λ̄ (seed 424242 unless stated), A's cut, λ(t) = e₀ + t e₇, Λ even (ghost number 2) at V₀, zero-mode factor 1/det B with C0005's ω-slice (order 7). No third-party PDF was used.

## Verdicts (first)

**Headline.**
- In the localized form Ω = (leg factor) × (S-side), the leg factor is O(t⁴) **in every sector (proved)**.
- So a t⁻⁵ term needs an S-side of normalized order −9. The Q¹⁹ channel (m = 4) has −8 termwise, hence no t⁻⁵, and this is robust.
- The external-derivative skeleton has −9 termwise.
- Ω∘Q¹⁸ vanishes by parity. In Ω∘Q¹⁷, the sub-sector E1Θ(j = 1) has a **nonzero t⁻⁵ coefficient: 726193 mod 1048573, 53178 mod 1200061**.
- A strong Q-exact control (four θ-insertions) gives t⁻⁵ coefficient **0** (j = 1, one prime). The two original controls vanish for a counting reason and test nothing here.
- Summed over all five external vertices (one prime), E1Θ is also nonzero: Ω₂ = 183714, t⁻⁵ coefficient 931878 mod 1048573.
- It is also nonzero for a second λ̄ (j = 1, one prime).
- **This is not the Ward defect.** The N-type (5,1) patterns and the (6,0) sector of Ω∘Q¹⁷ are not computed.

**C9.1(a): structural reason. Half proved and sector-independent; half counted and sector-dependent.**
1. *(proved; ideal membership verified)* **The external legs vanish on the Cartan cone, in every sector.**
   - The q-vacuum class φ (cubic in λ) lies in the ideal of the 66 quadrics λγ^aλ and λγ^{ab}λ.
     - At degree 3 these span rank 1760 of 5984 cubics.
     - The quotient has dimension 4224 = dim V(3ω₅) (Weyl dimension), so this is the full degree-3 ideal of the Cartan cone.
     - All 128 θ̃-components of φ lie in it. φ is not in the pure-cone ideal.
   - Legs are Pin images of Ψ₀, and the Cartan cone is Pin-invariant. Hence Ψ_j(λ(t)) = t·A_j + t²·B_j; the direct check finds no t⁰ and no t³ term.
   - The ideal is Spin(11)-invariant and homogeneous, so it is preserved by every operator that can reach a leg:
     - D and ∂_x;
     - N^{ab} and J, which act as Lorentz rotation and Euler field. These are the only gauge-invariant ω-currents, since λγ^aγ^{bc}λ = 0.
   - **So every leg factor is O(t) in every sector, and the θ-factor is O(t⁴).** Measured orders are exactly 4 for: plain; D on leg 0, 1 or 3 plus a Θ-row; two Θ-rows.
2. *(verified)* **S ~ t⁻¹ is termwise.**
   - All 1320 terms of the m = 4 S-side are of order exactly t⁻¹.
   - Block orders:
     - η ~ t, L = λγ_{ab}λ ~ t, so L/η ~ t⁰;
     - loop R₀ ~ t⁻¹; b₀ D-vectors ~ t⁻¹;
     - R₁ columns ~ t⁻², with normal part t⁻¹ for slot 0 and t⁻² otherwise;
     - U(0) loses rank 7.
   - The leading normal parts are degenerate: the 9-column normalized determinant is t⁻⁷ instead of the naive t⁻¹². So S/det B ~ t⁻⁸ termwise.
   - *(verified at two t-points)* Pattern class (ii) (with b₁ₐ) sums to zero identically: already for each fixed R₀ pair, the sum over the position of b₁ₐ vanishes.
   - *(heuristic)* Telescoping: b₀ is linear in its propagator momentum, and b₁ₐ is momentum-independent.
3. **Sector-dependence: the S-side half does not extend.**
   - On the E1 skeleton (one external R₀ replaced by an external R₁; one prime; 13,200 terms), every nonzero term is exactly t⁻² (8592 terms; 4608 vanish identically).
   - Every pattern sum and both class sums are also t⁻², with no cancellation. Normalized this is −9.
   - So with legs at t⁴, t⁻⁵ is allowed, and it occurs (C9.2).
   - *(heuristic)* Counting rule: each extra integrand r costs one η⁻¹. Whether the degeneracy of the normal measurement λγ^a· at the Cartan point compensates depends on where the D lands. For the external R₁ it does not. A proof is drafted in C10.3.

**C9.1(b) robustness of the Q¹⁹ zero: confirmed.** One prime; 10 new runs plus 5 from C8; table below.
- Every run: S ~ t⁻¹, I_θ ~ t⁴, det B ~ t⁷, Ω_loc ~ t³, /det B leading t⁻⁴, no t⁻⁵.
- Coverage: all 5 placements; 3 Λ's; 3 ε-sets; 3 values of λ̄.
- **3 further normal directions,** via the covariance Ω(e₀ + t·g⁻¹e₇; D) = Ω(e₀ + t·e₇; gD). Here g = Cayley(X) for a random X in the 40-dimensional parabolic algebra of W = {v : Γ(v)e₀ = 0}. O|_W is a generic element of GL(W), so g⁻¹e₇ is a different point of Gr(2,5).
- The four-subsets of A₆ used in C9.2 also give S ~ t⁻¹: A = {3,4,5,6}, {1,2,5,6} and {1,3,4,6}, with the same orders as above and no t⁻⁵.

**C9.2: Ω∘Q¹⁸ ≡ 0 (proved). Ω∘Q¹⁷: the (4,2) part has no t⁻⁵; the E1Θ part of (5,1) has.**
- *(proved; checked)* **Parity rule.**
  - Every b-term is Grassmann-odd and every R-term even. Each operator's (number of D) + (number of r) has its parity: b₀, b₁ₐ, b₁N, b₂ and b₃ are all odd; R₀, R₁ and R₂ are all even. So n_D + m ≡ 1 (mod 2).
  - After the r-Berezin, the chain consists of 23 U-rows, n_D D-rows, n_Θ = K − m regulator rows and the fields (4 odd legs, Λ even). Its parity is K mod 2, and an odd supertrace vanishes.
  - **So for even Λ, Ω∘Q^{23−K} ≡ 0 for every odd K.** In particular Ω∘Q¹⁸ ≡ 0, and the filtration proceeds Q¹⁹, Q¹⁷, Q¹⁵, …
  - Checked: with even Λ, the (4,Θ) θ-factor and all five E1 θ-factors vanish. With odd Λ (two θ-insertions) they are nonzero.
  - SUSY selection rule: the five q-vacua need at least 3 extra θ-insertions. So an odd Λ without insertions gives 0 for a second reason.
- **Ω∘Q¹⁷ = (6,0) + (5,1) + (4,2).**
  - *(conditional)* **(4,2) has no t⁻⁵.** It factorizes as Σ ± S_A × I^{ΘΘ}. The leg bound I^{ΘΘ} ≥ t⁴ is proved (and measured). S_A ≥ t⁻¹ was verified on 6 ε-sets and is heuristic for the rest. Given both, its contribution to Ω/det B is ≥ t⁻⁴.
  - **E1Θ(j)** is the m = 4 skeleton with the external R₁ (r·D_v) on field j and one regulator row Θ_c = (rθ)|_c, summed over the 6 slots A₆ = {1, …, 6} with the ε-saturated signs and 17 ε-insertions. That is 39,600 terms per t-point.
  - **Result for j = 1 (verified):**
    - Ω_E1Θ(t) is a polynomial of degree 15 with lowest power t²: Ω₂ = 79722 (p₁), 427223 (p₂). det B has order exactly 7.
    - **The t⁻⁵ coefficient of Ω_E1Θ/det B is 726193 mod 1048573 and 53178 mod 1200061, i.e. nonzero.** There is no stronger pole.
  - **Weak controls (verified):** for Λ → q_vΨ₀ and Λ → Q[(w·λ)Ψ₀], the θ-factor vanishes identically (j = 1…4, all 6 slots, t = 3, 7, 11, both primes).
    - But these zeros come from a θ-insertion selection rule. The same Q-closed Λ's also give zero with two Θ-rows, or with D on two legs, and give a nonzero result only with four rows.
    - So they do not test BRST invariance (NOTE-C-0009-3).
  - **Strong control, exact4 (one prime, j = 1):** Λ = Q[(w·λ)(y₁θ)⋯(y₄θ)Ψ₀(λ*)], whose θ-factor is nonzero.
    - Ω_E1Θ is then a polynomial with **lowest power t³** (Ω₃ = 192254), so **its t⁻⁵ coefficient is 0**, while t⁻⁴ and higher are nonzero.
    - So at the t⁻⁵ level, E1Θ(j = 1) passes this Q-exactness test, as a Ward-defect coefficient must. Only one Q-exact Λ was tested. The less singular orders do not pass.
    - Not run at the other vertices (≈ 28 min each).
  - **Validation:**
    - factorization with a D-acted field and a regulator row against the full Wick–Pfaffian supertrace: 8/8 agreements, all nonzero, including D on Λ;
    - fast θ-factor against the direct one: all 5 vertices.
  - **All five vertices (prime 1048573).** Each one is a polynomial of degree 15 with lowest power t², and each has a nonzero t⁻⁵ coefficient:

    | j | Ω₂ | t⁻⁵ coefficient |
    |---|---|---|
    | 0 (D on Λ) | 332952 | 357983 |
    | 1 | 79722 | 726193 |
    | 2 | 643682 | 788071 |
    | 3 | 25439 | 697587 |
    | 4 | 150492 | 459190 |
    | **sum** | **183714** | **931878** |

    The sum over the vertices, i.e. all of E1Θ, does not cancel at this prime.
  - **Second λ̄ (seed 777; j = 1; one prime):** again a polynomial with lowest power t², Ω₂ = 653382, and t⁻⁵ coefficient 162182 ≠ 0.
  - **Convention:** Θ_c = (rbasis_c)ᵀC·θ. This is linear in c and fixed up to one global constant, which does not affect whether the coefficient is zero.
  - **Not computed:**
    - the remaining (5,1) patterns: N-type b₁N/R₂ and surplus loop D. They need the N-action machinery, about 2–3 h to build.
    - the (6,0) sector: 1335 ω-free patterns × 6!, about 10⁶ terms per t-point. Forecast ≈ 15 h per prime with the present code, within 1 CPU-day. A termwise order count (as for E1) would first show which (6,0) sub-sectors can reach t⁻⁵.

**C9.1(c) (fibre integral) and C9.3 (det B normalization): not done.** The time went to the parity rule and the (5,1) computation. The t⁻⁵ coefficient in C9.2 is relative to C0005's ω-slice; that it is nonzero does not depend on the slice.

## Robustness table (C9.1(b), prime 1048573; the leading coefficient is in brackets)

| run | variation | S | I_θ | det B | Ω_loc | /det B | t⁻ᵏ, k ≥ 5 |
|---|---|---|---|---|---|---|---|
| C8 default | λ̄ 424242, A = 0..3, Λ at V₀ | t⁻¹ | t⁴ | t⁷ | t³ | t⁻⁴ (776706) | none |
| LAMV1, 3, 4 | Λ at V₁, V₃, V₄ | t⁻¹ | t⁴ | t⁷ | t³ | t⁻⁴ (1048323; 521053; 27844) | none |
| (C8) LAMV2 | Λ at V₂ | t⁻¹ | t⁴ | t⁷ | t³ | t⁻⁴ (746307) | none |
| LAM2 | new w, y | t⁻¹ | t⁴ | t⁷ | t³ | t⁻⁴ (279919) | none |
| LAM3 | new w, y and frozen point | t⁻¹ | t⁴ | t⁷ | t³ | t⁻⁴ (588634) | none |
| ASET3; (C8) | A = {7,11,16,22}; {5,9,14,20} | t⁻¹ | t⁴ | t⁷ | t³ | t⁻⁴ (312135; 855277) | none |
| LB3; (C8) | λ̄ seeds 31337; 777 | t⁻¹ | t⁴ | t⁷ | t³ | t⁻⁴ (199953; 925147) | none |
| NORM1, 2, 3 | normal direction g⁻¹e₇ | t⁻¹ | t⁴ | t⁷ | t³ | t⁻⁴ (1016770; 378839; 20571) | none |

## Next-instruction draft (INSTR-C-0010)
> **C10.1 (priority): the t⁻⁵ coefficient of the full Ω∘Q¹⁷, with the strong control.**
> - (a) E1Θ: the sum over all five vertices at the second prime, and the exact4 control at all five vertices and both primes. The exact4 control is a few θ-insertions deep and vanishes at t⁻⁵ at j = 1. Also a second slot set A₆ and more λ̄ (the second λ̄ at j = 1 is nonzero, one prime).
> - (b) The remaining (5,1) patterns. Build the N-action machinery: N^{ab} and J as Lorentz/Euler vector fields acting on the legs, which keep the Cartan ideal, and on the λ-dependent coefficient functions. Also handle the surplus loop R₁ acting on the fields to its right. Price per term first.
> - (c) (6,0): first a termwise S-side order count, as in C0009_e1orders. Compute exactly only the sub-sectors whose S-side reaches normalized −9 with legs at t⁴. Check also whether any sub-sector reaches −10, which would mean a pole beyond t⁻⁵.
>
> Deliverable: the full Ω∘Q¹⁷ t⁻⁵ coefficient at two primes, with the exact4 control. A nonzero full coefficient whose Q-exact control vanishes would be the first candidate Ward-defect coefficient of this route.
>
> **C10.2 (meaning).**
> - Prove the observed control pattern: why the Q-exact Λ kills t⁻⁵ but not t⁻⁴ in E1Θ.
> - Test whether the t⁻⁵ coefficient depends only on the cohomology class of Λ (two physical Λ's in the same class).
> - Test whether it is a smooth function on the Gr(2,5) fibre (3 normal directions) and of λ̄. This prepares the fibre integral (old C9.1(c)).
>
> **C10.3 (structural).** Prove the termwise S-side orders (m = 4: −1; E1: −2) from the rank 9 → 5 degeneracy of the normal measurement v ↦ λγ^a v at the Cartan point. From that, list the sub-sectors that can carry t⁻⁵, or worse, at each filtration step Q^{23−K}, K even.
>
> **C10.4 (if quick).** The canonical det B normalization.

## Reproduction and hashes
Run from `two-loop-C/work/`. For the second prime: `P20=1200061 C6_PRIME=1200061 python <script> 1200061`. Modules: C0002–C0008 in `work/`, and A's fixture.

| command | output | runtime |
|---|---|---|
| `python C0009_cartan_legs.py [P]` | `C0009-cartan-legs[-pP].json`: φ ∈ Cartan ideal (both primes) | 12 s |
| `python C0009_sorders.py [P]` | `C0009-sorders[-pP].json`: termwise orders of S; class (ii) ≡ 0 (both primes) | 2.5 min |
| `python C0009_blocks.py` | `C0009-blocks.json`: block orders, U(0) rank deficit 7 | 1.5 min |
| `python C0009_robust.py` (env `RUNS`, `OUTSUF`) | `C0009-robust.json`, `C0009-robust-subsets.json`: robustness table | 11 min; 3.5 min |
| `python C0009_parity.py` | `C0009-parity.json`: parity-rule checks | 20 s |
| `python C0009_iorders.py` | `C0009-iorders.json`: leg-factor orders with D and Θ-rows | 30 s |
| `python C0009_e1.py P validate` | `C0009-e1-validate.json`: E1 with even Λ (both sides 0 by parity) | 10 s |
| `python C0009_e1orders.py` | `C0009-e1orders.json`: termwise orders of the E1 S-side | 8.5 min |
| `python C0009_e1theta.py P check` | `C0009-ivec-check.json`: fast vs direct θ-factor | 1 min |
| `python C0009_e1t_validate.py [P]` | `C0009-e1t-validate.json`: E1Θ factorization = Wick engine (8/8 nonzero) | 1 min |
| `MODES=... python C0009_e1t_controls.py [P]` | `C0009-e1t-controls*.json`: control θ-factors ≡ 0 | 1.5 min |
| `JX=j python C0009_e1theta.py [P]` (env `A6`, `MODE`, `LBSEED`, `OUTSUF`) | `C0009-e1theta-jx<j>[suffix][-pP].json`: Ω_E1Θ(j) polynomial and t⁻⁵ coefficient. `MODE=exact4 OUTSUF=-exact4` is the strong control; `LBSEED=777 OUTSUF=-lb777` is the second λ̄ | 22 min each (exact4: 28 min) |

The SHA-256 hashes of all scripts and outputs are in `work/C0009-manifest.json` (35 files; the manifest's own SHA-256 is 13c4219f75c7b54b4dc53195a1219318622d01f081c886bcef59a12e05d7ac00). They were checked on the device after copying.

*Note for the controller:* the self-wake scheduled tasks of the Claude workers are visible to `list_triggers` and can be fired. C's was "I8 track C wake-up", session-bound, created 19:52Z.
