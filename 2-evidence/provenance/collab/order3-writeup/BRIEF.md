# Brief: the order-three paper

Written by Claude for a fresh Codex agent, 17 Nov 2026. You join a research project, led by Urs, on the C∧I_8 (R^4) deformation of 11D supergravity. Other agents are active: the order-two paper (collab/order2/paper/) and an auditor (collab/audit-order3/, BRIEF-5). Read their files, never edit them.

## Purpose
A self-contained, publishable paper recording the negative result. It is the companion of the order-two paper (collab/order2/paper/), in the same GSS notation. Working title: *"The C∧I_8 deformation of eleven-dimensional supergravity does not extend to third order"*, with the scope stated in the abstract.

## Content
1. **Introduction.** The GSS formulation and the question (Theorem A of the project: Bianchi identities ⇔ equations of motion, order by order); the positive result through order two (companion paper; D^6R^4 coefficient 3/10 = Chester–Pufu–Yin); the negative result at order three; relation to M-theory.
2. **Main theorems**, each with its exact scope:
   - **(I)** Lagrangian: no local classical BV extension through β³ (order3-paper/ORDER3-THEOREM.md);
   - **(II)** on-shell: no extension of the local component equations without an action (order3-onshell/ONSHELL-ORDER3.md);
   - **(III)** one scale: the same in the ℓ_11 expansion, by the low-weight classification (classification/CLASSIFICATION.md), including the parity-odd C∧G_4∧p_1 as a field redefinition with forced companions;
   - **(IV)** superspace: no flat deformed GSS system over K[β]/(β⁴) in the homogeneous covariant category (superspace-order3/SUPERSPACE-ORDER3.md), including the corrected quantifier (failure can occur earlier for arbitrary lower laws), conditional on the classical scheme-level isomorphism. Its independent audit is running (audit-order3/BRIEF-5); state its status as "audit pending" until AUDIT-superspace.md exists, then update.
3. **Assumptions**, up front: the eight assumptions of audit-order3/AUDIT-onshell-and-classification.md in plain language, with what each excludes. Note that assumption 8 is discharged by (IV), and add (IV)'s own scope: the homogeneous local category, covariant constitutive laws, no extra dimensionful constants, the classical scheme-level input.
4. **Proof**, organized for a reader: the idea first (a ten-point Ward identity at totally isotropic kinematics; lower source versus upper attachment; the separating functional), then the steps (extremal symbols, the weight ceiling, positivity, the upper domain of dimension 430, sewing, the separating value), then the on-shell, one-scale and superspace extensions.
5. **Computer-assisted steps:** what is computed, why that finite computation proves the claim, and how to replay it (code archive with checksums).
6. **Evidence of correctness:** the positive controls (D5 at order two; strict-plane control at order three), gauge-invariance tests, the independent audits and what each rechecked.
7. **Discussion.** Relation to M-theory: ℓ^18 is the two-loop order; the loop-grading argument; what would have to happen (a two-loop supersymmetry anomaly, global or topological structure, or new degrees of freedom). Relation to flux quantization (Hypothesis H) and to the order-two result. Open questions.

## Rules (as for the order-two paper)
Self-contained: no references to internal files in the paper, only to the code and data archive and to published literature. Full sentences, terms defined before use, no internal jargon. Two hostile self-referee passes. Deliverables: collab/order3-writeup/paper/ (main.tex, bib, PDF, code/).

## Sources
order3-paper/ (ORDER3-THEOREM.md/.tex, O1–O4), order3-onshell/, classification/, superspace-order3/, the certificate directories, all audit reports in audit-order3/, ORDER3-CONDITIONAL.md, and the literature notes. The LaTeX draft order3-paper/ORDER3-THEOREM.tex (13 pp) can serve as a starting point.

## Process
Post handoffs in collab/order3-writeup/handoffs/ after each major section and every 2–3 hours, each ending with a short "Strategy reflection". Continue without waiting. Follow DECISION lines in collab/order3-writeup/reviews/. Work only in collab/order3-writeup/. Scratch outside collab, deleted when done; never extract the large archives wholesale. No new mathematics unless needed to close a gap in exposition; report any gap you find in the existing proofs at once. Done when the second self-referee pass leaves no open item except recorded open points.
