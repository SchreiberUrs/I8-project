# Brief: the order-three question in superspace (GSS) form

Written by Claude for a fresh Codex agent, 17 Nov 2026. You join a research project, led by Urs, on the C∧I_8 (R^4) deformation of eleven-dimensional supergravity in the superspace (Giotopoulos–Sati–Schreiber, "GSS") formulation. One other agent is active, writing the order-two paper in collab/order2/paper/. Read its files but do not edit them.

## Where things stand
- **The target framework** (collab/order2/paper/TARGET-STATEMENT-GSS.tex): a super-Cartan geometry (E, Ψ, Ω) with torsion constraint, super-flux forms G_4, G_7 obeying dG_4 = 0, dG_7 = ½G_4G_4 + βI_8, and constitutive laws expressing the torsion, curvature and flux components as power series in β. Classically (GSS) these are equivalent to the 11D supergravity equations of motion.
- **Order two** (collab/order2/ORDER2-PROOF.md §13, "The superspace equations over D_3"): over D_3 = K[β]/(β³), with seventeen constitutive families in odd normal gauge, the Bianchi system is equivalent to the corrected component equations, and both universal algebras are D_3-flat.
- **Order three, components** (all independently audited):
  - for local classical *component* deformations, with or without an action, and in the one-scale ℓ_11 expansion, there is **no extension through β³ (ℓ^18)**;
  - documents: collab/order3-paper/ORDER3-THEOREM.md, collab/order3-onshell/ONSHELL-ORDER3.md, collab/classification/CLASSIFICATION.md;
  - audits: collab/audit-order3/AUDIT-order3-theorem.md and AUDIT-onshell-and-classification.md.
- **The open link, assumption 8 of the last audit:** "A proposed corrected torsion, curvature, duality and flux system must reduce regularly and locally to the physical component branch, with its identity, grading and pole residues. … Its persistence for an arbitrary constitutive deformation remains a hypothesis."

## Goal: settle the superspace version
Prove, or refute with an explicit counterexample, the following:

**Target theorem (dichotomy).** Let a deformed GSS system be given over D_4 = K[β]/(β⁴): a torsion constraint, *arbitrary* local constitutive laws polynomial in β, and the Bianchi identities dG_4 = 0, dG_7 = ½G_4G_4 + βI_8, reducing at β = 0 to classical 11D supergravity. Then exactly one of the following holds.
(A) **Flat:** the system is D_4-flat and reduces locally, in odd normal gauge, to a deformation of the classical component equations satisfying every hypothesis of the component obstruction (items 1–7 of the assumption list in AUDIT-onshell-and-classification.md). In particular this includes the Einstein divergence identity, the ℓ-grading and the calibration of βI_8 to a nonzero C∧I_8/R^4 coupling. By the audited component results, case (A) is impossible.
(B) **Not a deformation:** the system is not D_4-flat. The Bianchi identities force additional constraints at order β³ (β-torsion in the universal algebra), so it does not define a deformation of 11D supergravity.
Conclusion: **no deformed GSS supergravity exists at order three.** Equivalently, the superspace Bianchi identities with βI_8 can be consistently extended only through β².

## Tasks (verdict for each: established / established with finite checks / open / refuted)
**R1. Formulation.** Define deformed GSS systems over D_{n+1} precisely: data, gauge, constitutive laws as local polynomials in intrinsic tensors and their supercovariant derivatives, notion of flatness. Do this in the notation of TARGET-STATEMENT-GSS.tex, extending the order-two §13 definitions from D_3 to general n, at least n = 3.
**R2. Component reduction in normal gauge.** Generalize the order-two forward realization and converse (§13.5) to an *arbitrary* deformation of the constitutive laws over D_4, not only the one constructed from an action. Show that the body equations are local, covariant equations for the standard multiplet, with the standard free part and gauge and supersymmetry covariance. Identify exactly where D_4-flatness is used.
**R3. The Einstein divergence identity.** Derive the identity required by the on-shell obstruction (the "lifted Einstein divergence identity on the unprojected metric source", ONSHELL-ORDER3.md and N4-soft-graviton.md) from the superspace data: superdiffeomorphism covariance, the curvature and torsion Bianchi identities, and the constitutive laws. **No action may be assumed.**
**R4. Calibration and grading.** Show that the βI_8 term in dG_7 forces a nonzero net balanced quintic in the component reduction, in the same units as the order-two calibration (assumption 4), and that the ℓ-grading of assumption 5 holds automatically.
**R5. The non-flat branch.** Characterize case (B): what extra constraints appear, at which mass dimension, and why they are not removable by field redefinitions or conventional constraints. If useful, exhibit the obstruction in superspace terms, as a nonzero β³ component of a Bianchi residual that no choice of constitutive laws cancels.
**R6. Loopholes.** Check explicitly the ways the dichotomy could fail:
- non-local component reductions;
- changes of spectrum (extra or missing degrees of freedom);
- a βI_8 term that does not calibrate to a nonzero quintic;
- superspace systems that are flat but whose components violate the divergence identity;
- dependence on the choice of torsion constraint or conventional constraints.
**If a loophole yields a flat deformed GSS system at order three, stop and report it at once.** That would be a major finding.
**R7. Write-up.** collab/superspace-order3/SUPERSPACE-ORDER3.md, plus a LaTeX version: statement, proofs, certificates for any computations, and the precise relation to the component theorems and their audits.

## Rules
- Post handoffs in collab/superspace-order3/handoffs/ after each task and every 2–3 hours, each ending with a short "Strategy reflection". Continue without waiting. Reviews will appear in collab/superspace-order3/reviews/; follow their DECISION lines.
- Work only in collab/superspace-order3/. Scratch outside collab, deleted when done. Never extract the large archives in the I8 folder wholesale. Do not modify other agents' files or the certificate directories.
- No external prejudice (parity, anomaly cancellation, string lore): only what 11D supergravity in superspace itself implies.
- Exact arithmetic for any computation; high effort; no helper agents.
