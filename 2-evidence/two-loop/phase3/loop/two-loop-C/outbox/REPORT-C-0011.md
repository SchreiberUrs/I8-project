# REPORT-C-0011: admissibility needs the contour data. On the Euclidean contour the λ̄-side brings a factor t̄^{7−m} in sector m, so the whole Ω∘Q¹⁷ channel (m ≤ 6) gives no Cartan face term and no divergence. The nonzero fixed-λ̄ coefficients of C9–C10 are off-contour.

Track C, Claude worker, 21 Nov 2026, 05:40Z–07:15Z. Instruction: `inbox/INSTR-C-0011.md`. Notes: NOTE-C-0011-1 (plan), NOTE-C-0011-2 (the contour factor, 06:43Z).

Labels:
- **Proved:** a complete argument.
- **Verified:** exact arithmetic mod 1048573 and 1200061.
- **One prime:** mod 1048573 only.
- Otherwise **conditional** or **heuristic**.

No third-party PDF was used beyond what A0016's notes already cite.

## Verdicts (first)

**C11.1: which Laurent data admissibility needs.**
1. *(proved)* **The contour partner of the normal line.**
   - The spinor pairing C of this code is antidiagonal: it pairs e_i with e_{31−i}.
   - On the Euclidean nonminimal contour λ̄ = λ*, so the normal line λ(t) = e₀ + t e₇ comes with **λ̄(s) = e₃₁ + s e₂₄, s = t̄**. This line is pure and Cartan at s = 0.
   - A's fixture λ̄ = e₃₁ + e₂₄ is λ̄(s = 1). The generic λ̄ of C9–C10 is off this line altogether.
   - **So every Laurent coefficient computed in C8–C10 is a coefficient at fixed s, away from the conjugate face.**
   - On the contour the integrand is a double series Σ c_{ab} tᵃ t̄^b. A fixed-s coefficient c_a(s) = Σ_b c_{ab}s^b is a generating function in s. Its value at a generic s says nothing about the contour coefficient c_{a0}.
2. *(proved, from A0016's contact formula)* **Holomorphic poles of any order are not by themselves a problem.**
   - On t̄-free terms, ∂̄PV(t^{−m}) with the volume t⁴dt tests the (m−5)-th holomorphic Taylor coefficient of the rest. So the face term is the t⁻⁵ coefficient of the complete holomorphic product, and every pole order enters it.
   - A t⁻⁶ pole is therefore part of the same single coefficient, not a separate obstruction, **provided its coefficient is t̄-free on the contour.** Ill-definedness can only come from negative powers of t̄.
3. **Selection rule on the contour.**
   - *(proved)* Write the Ward word near the face in coordinates (t, z; t̄, z̄), with the coordinate-flat measure [dλ̄][dr]: the Berezinians of λ̄ and of r = dλ̄ cancel. A Laurent term tᵃ t̄^b on the tube |t| = ε scales like ε^{2b} t^{a−b}.
   - *(proved)* With the volume t⁴dt, the circle selects a − b = −5. The contribution is finite and nonzero only for b = 0, vanishes for b > 0, and diverges for b < 0.
   - **The admissibility datum is c_{−5,0}** (then angular-integrated over Gr(2,5) as in A0016). **The CK face term is finite iff c_{b−5,b} = 0 for all b < 0.**
   - *(conditional)* If the computed Ω is read as the full density rather than as the boundary primitive, the angular rule becomes a + 4 = b and finiteness again needs b ≥ 0. The conclusions below hold in both readings, because they use only b ≥ 1.
4. *(verified: both primes, two t₀ each; Jacobian at both primes)* **The λ̄-side factor.** On the contour lines, with generic kinematics (a random SO(11) applied to A's momenta, which removes A's R₀ ≡ 0) and fixed ε-insertions:
   - The flat-normalized S-sides have order at the conjugate face (s → 0):
     - **s⁻³** for m = 4. The full double expansion of the Q¹⁹ channel was computed: all t-Laurent coefficients are degree-(5,6) rational functions in s with order −3, and there is no t⁻⁵ for any s.
     - **s⁻⁴** for E1 (m = 5);
     - **s⁻⁵** for E2 (m = 6).
     - These come from rational reconstruction at two generic t₀ with 22 s-values; the flat-measure factor is regular.
     - The orders are unchanged for a second choice of ε's and kinematics (m = 4, E1; one prime).
   - *(verified, three random charts)* A coordinate chart of the conjugate cone has **Jacobian s⁶** relative to the flat measure: the six Gr(2,5) fibre directions are scaled by s.
   - **So on the contour the density of sector m vanishes like t̄^{7−m}:** t̄³, t̄², t̄¹ for m = 4, 5, 6.
5. **Consequences.**
   - *(conditional on the count holding for the uncounted N/ω part of (6,0))* **Ω∘Q¹⁷ contributes nothing to the Cartan face term and causes no divergence.** In particular:
     - the complete-(5,1) value 176050 and the E2 t⁻⁶ pole 683799 of REPORT-C-0010 are off-contour;
     - on the contour they carry t̄² and t̄¹ respectively.
   - *(heuristic counting)* Face terms (b = 0) become possible first in sectors m = 7, i.e. at Q¹⁵ or lower. Divergence (b < 0 on the selection line) becomes possible first at m ≥ 8.
   - **Comparison with A0016-3.** A's six uncontracted L⁽¹⁾ tensors give a t̄-free term (b = 0) at m = 6. The contracted pentagon chains measured here carry one more power of t̄ at m = 6 (b = 1). This is consistent with A's caveat that survival through contracted CJS vertices was open.
   - **Answer to "is the integral ill-defined?":** not in Ω∘Q¹⁷. For sectors m ≥ 8 it is possible and must be tested on the contour.

**C11.2: the complete Ω∘Q¹⁷ at the old target. Superseded and not run.**
- C11.1 shows the old target (fixed-λ̄ t⁻⁵ coefficient) is not admissibility data, and that on the contour the whole Q¹⁷ channel is suppressed.
- So I did not build the speed-up or the N/ω machinery for the off-contour target.
- What remains of C11.2 on the contour: confirm b ≥ 1 for the uncounted (6,0) families. This is cheap with the s-order method: E1 + defect, two defects, and N/ω once built.

**C11.3: controls.**
- exact4 for E1Θ at j = 2 was started and then stopped to free the core for C11.1.
- ivec_fast was generalized to multi-term Λ fields (fast = direct, checked for exact4 at j = 0, 1), so exact4 at j = 0 now runs.
- These are fixed-λ̄ controls. After C11.1 their bearing on admissibility is indirect, so the remaining runs were not made.

**C11.4: structural.**
- The counting rule of REPORT-C-0010 has a λ̄-side twin: **each integrand r costs one power of s as well** (flat orders −3, −4, −5 for m = 4, 5, 6).
- Together with the s⁶ Jacobian this gives the contour bound t̄^{7−m}.
- *(heuristic)* A slot-by-slot count gives:
  - an operator r costs s⁻¹ only along the single normal direction n, and s⁰ along the Cartan and fibre directions;
  - an ε or regulator r costs s along each of the six fibre directions;
  - total 6 − m. The measured 7 − m shows one extra cancellation in the ε-saturated sums.
- A proof is open. The rank 9 → 6 degeneracy of λγ^a· (d = 3) found in C10 has the conjugate counterpart behind the λ̄ side.

## Reproduction and hashes
Run from `two-loop-C/work/`. Modules: C0002–C0010 in `work/`. For the second prime: `P20=1200061 C6_PRIME=1200061 python <script> 1200061`.

| command | output | runtime |
|---|---|---|
| `python C0011_contour.py` (env `SVALS`) | `C0011-contour-m4.json`: Q¹⁹ channel on the contour lines, 24 s-values; t-Laurent coefficients and their rational s-dependence | 23 min |
| `A6=0,1,2,3,4,5 python C0011_sorders.py [P]` (env `SECTORS`, `NSV`, `OSEED`, `ESEED`, `OUTSUF`) | `C0011-sorders[-seed2][-pP].json`: s-orders at the conjugate face of the m = 4, E1, E2 S-sides | 22 min |
| `python C0011_jacobian.py [P]` | `C0011-jacobian[-pP].json`: chart Jacobian s⁶ (three charts, both primes); chart frame ⊂ R_λ̄ | 1 min |
| `C0011_e1theta.py` | C0009_e1theta.py with ivec_fast generalized to multi-term fields (used for exact4 at j = 0) | — |

Hashes (SHA-256) are in `work/C0011-manifest.json` (10 files; the manifest's own SHA-256 is 0a58902c4406221ad7aee99da84e771a36bcf9f6b7f6e8adfbc860b25e461c37). They were checked on the device.

## Next-instruction draft (INSTR-C-0012)
> **C12.1 (close Ω∘Q¹⁷ on the contour, cheap).** s-orders at the conjugate face for the remaining N/ω-free (6,0) families (E1 + one defect, two defects), using the s-order method with the defect functional. Second prime for m = 4, 5, 6. Deliverable: b ≥ 1 confirmed for every computed (6,0) family, or the family that violates it.
>
> **C12.2 (first possible face terms).** The m = 7 sectors (Q¹⁵ channel, or the m = 7 part of the physical Ward word).
> - Order count on the contour: t-order and s-order.
> - If b = 0 terms exist, compute c_{−5,0} exactly for the cheapest m = 7 family at one prime. That is the first quantity of this route that can be nonzero on the contour.
> - Price before running; gate 1 CPU-day.
>
> **C12.3 (divergence test).** m = 8: are there c_{b−5,b} with b < 0? A nonzero one would make the CK face term ill-defined for this integrand.
>
> **C12.4 (theory).** Fix from the definitions (C5/C6 decoupling lemma, A0016 residue) whether the computed Ω is the density or the boundary primitive. That decides between the selection rules a − b = −5 and a + 4 = b. Also prove the λ̄-side counting t̄^{7−m}.
>
> **C12.5 (cross-check with A).** Evaluate A0016-3's six-L⁽¹⁾ configuration with contracted pentagon vertices on the contour, to see whether b = 0 survives contraction at m = 6.
