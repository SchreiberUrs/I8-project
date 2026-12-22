# Paper 3: outline (draft 1, 19 Nov 2026, Claude)

Working title options:
- *The order-three obstruction of the C∧I₈ deformation as a two-loop anomaly problem*
- *Can a two-loop anomaly of eleven-dimensional supergravity cancel the order-three obstruction?*

Status keys: **[R]** released and audited · **[L-A]** loop result, audited by the other loop track only · **[L]** loop result, unaudited · **[T]** theorist memo, audit running · **[C]** conditional on stated physical premises. *Everything except [R] needs an independent audit before submission.*

## Abstract (either outcome)
The C∧I₈/R⁴ deformation of 11D supergravity exists through second order and is classically obstructed at third order, ℓ_P¹⁸, exactly the two-loop order. We formulate the condition under which a two-loop supersymmetry anomaly of pure supergravity can cancel the obstruction, as a class equation in local BV cohomology. We reduce it to finite, explicit tests and determine the structure of both sides at low valence. [Outcome sentence: either the measured value on a guaranteed detector, or the precise remaining computation.] We also record what M-theory consistency would predict, as a conditional, falsifiable statement.

## 1. Introduction
- Literature: the tower of higher-curvature corrections is routinely taken for granted without addressing existence order by order; cite as a list, not singled out (as in overview §3 "Relation to the existing literature": VW95, DLM95, GGV97, RT97, GKV00, Ts00, GV05, CPY18, BCP20, BCHR20, BGGPS26 = 2609.31829, BGPS26 = 2611.23369).
- The classical results (order two, order three: [R]); the numerical coincidence of ℓ_P¹⁸ with the two-loop order.
- The question and why it matters for M-theory at this order. State plainly that this is not evidence either way.

## 2. The cancellation equation [L] [T]
- The quantum master equation at ℓ_P¹⁸: ħ-counting (exponents 3L+2j); sB₁₈ + Â₂ + b³O = 0 after lower matching; the one-loop bracket ½(Γ̂₁,Γ̂₁) (A1, A3, theorist S1).
- Scheme independence after mass-independent matching. **Remark:** a regularization preserving the full Ward identities forces [Â₂] = 0 and excludes cancellation.
- Valence descent: connecting maps; the obstruction group is a lifting-step quotient (rigid H¹ modulo the lower-change image L); completeness criterion via stabilizing affine images (theorist S1).

## 3. The classical side [R] [L] [T]
- [O] ≠ 0 [R]. The finite-jet lemma π₁₁[O] ≠ 0 (A2) [L].
- Normalization of the scalar condition: μ = −2, 442368, Q = 160875·A, conditional on χ₉ = 0 [R as "derived"]; the χ₉ reduction (CHI9, CHI9-SEVEN).
- Ten-plane restriction and separation from brackets of homogeneous lower interactions [T].
- (If B-0008 decides it) the classical nine-plane test res_{H₉}[O] [L].

## 4. The anomaly side: structure [L] [T]
- The two-loop ∂¹²R⁴ pole completes in full superspace, quartic in W (B1): the pole alone forces no anomaly.
- The odd-dimensional trace obstruction of dimensional reduction; the projected prescription; the literal prescription is inadmissible (B3, A3).
- Route U: overall two-loop poles only; closed-form vacuum residues R_D; calibration on 438/−53 rebuilt from CJS trees (A4, A5). Methods section: `loop/two-loop-A/outbox/DRAFT-route-U-methods.md`.
- No characteristic-class (Green–Schwarz/descent) formula: no degree-13 parent (A4).
- Strict Schwinger Ward identity: two theta source-tensor families with existing residues [T], to be validated in A-0012.

## 5. Lowest valence [L] [L-A]
- Ward cohomology zero at 4, 5, 6 physical fields (B4).
- Seven fields:
  - 4 ≤ dim H¹_rigid ≤ 1472, with dim L ≥ 5;
  - the nonsoft pilot is blind (WZ theorem, B5 NOTE 13, audited by A in A8);
  - consistent classes are supported on soft/collinear loci (B5);
  - **[O] is removable on all nine minimal four-origin reads and the first higher read by one explicit rational sextic change** (A10, A11, B6; fill v_**);
  - completeness of the local tests is open (B7, ≥ 189 local classes at the next order).
- Interpretation: the first decisive read lies between 7 and 10 fields.

## 6. Decisive tests and their cost [T] [L]
- A guaranteed nine-plane detector at ≤ 11 slots, with required quantum value −b³ [T].
- The finite complete criterion: ten-plane values + ambient counterterms, ≤ 16 BV slots [T].
- Cost model and benchmarks (A6–A9, A12): what a measurement would take.
- The measurement itself, if it was carried out (A-0012 and later).

## 7. Conditional predictions [C]
- M-theory consistency: under the listed assumptions (degrees of freedom; mass-independent matching; no global/boundary/nonlocal loopholes), [Â₂] = −b³[O]. This is a Green–Schwarz-type constraint fixing b³, and, given χ₉ = 0, Q = 160875·A.
- Compactification predictions (theorist, under audit). State the exact premise list (common compact local subtraction; IIA Wilson matching; RR/Ramond source transfer; geometric scalar transport):
  - two-torus: the pure class vanishes on a nine-plane;
  - circle + IIA: the nonzero compensating component on a ten-plane.
- The cheap falsification tests: the one-loop IIA insertion; the six-particle IIB combination; the classical nine-plane test.

## 8. What remains
The eleven-dimensional measurement on the guaranteed detector, the ambient lift from the ten-plane, seven-field completeness, χ₉.

## Appendices
Replay and evidence map (claim IDs; supplementary archive), conventions, audits.

## Sources to draw on
- `loop/STEERING.md` §6 (decision log), DIGEST.md;
- reports A-0001…A-0012 and B-0001…B-0008;
- `work/two-loop-strategy/` (memo, proofs), the audit `work/audit-two-loop-strategy/` when done;
- public `2-evidence/two-loop/` (Stage 1, Gate A2, CHI9, CHI9-SEVEN, LIT-PHASE2).
