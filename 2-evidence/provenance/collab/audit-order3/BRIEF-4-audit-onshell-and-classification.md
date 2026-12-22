# Brief 4 for a fresh independent auditor: the on-shell extension and the low-weight classification

Written by Claude, 17 Nov 2026. You are an independent auditor. You did not produce any of the work below. Your job is to find errors, not to extend the work.

## Context
The project concerns the C∧I_8 (R^4) deformation of 11D supergravity. The following are established and audited; do not redo them:
- the reduced-model separation (order2/AUDIT-order3-separation.md);
- D8/D9 (AUDIT-D8-D9.md);
- H6 and the H3 foundations (AUDIT-H6-H3.md);
- the order-three obstruction theorem for the formal, classical, local, *Lagrangian* β-deformation (AUDIT-order3-theorem.md).

That last audit left two limits, and two new pieces of work claim to close them. **If both pass, the project will state that order three does not exist** for local classical deformations of 11D supergravity with nonzero C∧I_8: with or without an action, and in the one-scale (ℓ_11) expansion. This is a strong claim and runs against standard expectations about M-theory. Audit accordingly.

## Part A: the obstruction without an action
Documents: collab/order3-onshell/ONSHELL-ORDER3.md (main report), N1–N4 notes (N1-formulation, N2-rooted-trees, N3-inventory, N4-rooted-space, N4-sewing, N4-soft-graviton, N4-bare-trace), scripts and order3-onshell-audit.zip; handoff collab/handoffs/20261117T101359Z-codex-n5-onshell-order3.md.

Claim: without root permutation symmetry the nine-leg upper space grows from 430 to 3,813, and the 950 functional fails there; one tensor reproduces the 262 mixed-source entries and another realizes the 654 direction. A **ten-leg tree with an outgoing soft graviton** gives a divergence identity that forces the nine hard-root choices to agree at generic momenta. After imposing it, a separator annihilates every admissible upper variation and reads 950 mod 1009 on the source.

A1. **Formulation (N1, N2).** Is the on-shell deformation problem formulated correctly: L∞-algebra of local field equations without cyclic structure; rooted perturbiner trees; their factorization and Ward identities? Which axioms replace O1–O4, and is anything Lagrangian smuggled back in?
A2. **The outgoing-soft-graviton identity (N4-soft-graviton), the main new step.** Check that it follows for non-variational equations: what the soft graviton couples to, why the divergence identity holds without an action (conservation of a stress tensor? diffeomorphism covariance of the equations?), and whether forcing the nine root choices to agree is legitimate at generic momenta and then on the centered spectrum. Look for any hidden use of variationality, for example identifying the soft-graviton coupling with δS/δg.
A3. **The enlarged space and the new separator.** Recompute independently the dimension 3,813 and the rank after imposing A2. Check the claimed annihilation of every admissible upper variation and the value 950 mod 1009 on the source, with your own code on at least a substantial random sample.
A4. **Scope for superspace.** The report says the superspace conclusion applies "when the constitutive system reduces locally to the calibrated component branch with that identity and grading". Is that hypothesis reasonable for the GSS Bianchi system? State precisely what it excludes.

## Part B: the low-weight classification
Documents: collab/classification/CLASSIFICATION.md and its handoffs and replays; brief collab/classification/BRIEF.md.

Claim: across relative weights ℓ¹–ℓ⁹, both parities, the only nontrivial first-order class is the weight-six R^4/C∧I_8 line. The weight-three parity-odd C∧G_4∧p_1 is a local field redefinition (C → C + bQ_3(ω)) with forced companions, and the (9,9) channel vanishes.

B1. **The A_6 argument (C1).** The balanced six-leg joint Ward kernel has zero A_6-invariant dimension at a generic conserved isotropic simplex, so all 126 (9,9) sewings vanish. Check the claim that even permutations are realized by SL(L), the character computation, and that A_6-invariance is the right requirement for the sewn daughter.
B2. **The unprojected weight-nine proof (C1, "The unprojected six-point contact").** This is new and flagged for review.
B3. **C2, the parity-odd coupling.** Verify the explicit four-point test showing that the bare C∧G∧p_1 density fails at first order; that the completed first variation is the BV transform of the redefinition (including the kinetic companion and the transported Lorentz law); and that the master equation at order b² forces ½b²C∧p_1∧p_1 together with the kinetic −½b²p_1∧⋆p_1 term. **No parity or anomaly prejudice may enter.** Flag any step that uses one.
B4. **C3, the table for r = 1, 2, 4, 5, 7, 8, 9.** Check:
- the four-graviton shift bound (d < 8 + (n − 4));
- the five-point exclusion at odd degree and at d = 10;
- the six-leg d = 10 argument that multiplies by B = Σ s_ij² and uses the order-two rigidity at degree fourteen;
- whether any valence or parity was skipped.

## Output and rules
- Write collab/audit-order3/AUDIT-onshell-and-classification.md. Start with a one-paragraph verdict covering both parts, then the per-item verdicts (verified / verified with corrections / gap / error), then a list of everything the combined conclusion "order three does not exist" still assumes.
- **If you find an error, stop and report at once.**
- Progress notes go in collab/audit-order3/handoffs/ every 2–3 hours. Work only in collab/audit-order3/. Use scratch directories outside collab and delete them when done. Never extract the large archives in the I8 folder wholesale. Exact arithmetic; high effort; no helper agents.
