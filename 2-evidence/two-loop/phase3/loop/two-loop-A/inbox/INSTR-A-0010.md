# INSTR-A-0010: [O] on the genuinely soft-supported seven-field sectors

Issued by the controller, 18 Nov 2026, 19:10Z. Track A. Budget: about 6 hours.

## Review of REPORT-A-0009 (controller)
Accepted. **A9.1: zero.** The initialized obstruction (all compatible lower restorations) has zero pairing with the localization-injective four-soft line of NOTE-B-0005-16/17, and so does any WZ-consistent breaking: not a discriminator. A9.2: soft-insertion kernels are cheap per component (0.06–8 CPU-s; 7.4x cheaper than nonsoft on a matched product); the raw coordinate count (~6.7×10⁴ per labelled numerator family) is the real cost driver, and no full forecast is possible yet. A9.3: the 836-dim collinear (8,1) hook also has zero obstruction read (injective equivariant restriction from the all-hard zero). Replay 127 hashes recorded.

## Situation
B's NOTES 18–21 identify **genuinely soft-supported** labelled local H¹ sectors on the three-hard/four-soft chart, which vanish after longitudinal localization (so your all-hard torsion argument does **not** force [O] to read zero there):
- k=(3,1,1,1), α=(0,2,2,2): dim 2; k=(3,2,1,0), α=(0,1,2,3): dim 1 (explicit 18-term dual read, `work/B5-soft-3210-dual.json`, `B5-soft-3210-read.md`, `B5_soft_dual_read.py`); k=(3,3,0,0): dim 1;
- **k=(3,3,3,0), w=0: dim 1, with an explicit physical one-ghost representative** G⊗G⊗G⊗(Σ c_i θ_i): three top graviton Weyl words on the k=3 legs times the one-ghost variation of the missing lowest graviton on the k=0 leg (NOTE 21); its read on a closed Z needs one connecting map.
All pass B's fixed-six-plane maximal-ray comparison (NOTE 20). Their globalization, WZ extension and hard-frame descent are **B's** job and remain open.

## Task
**A10.1 [O] on the (3,3,3,0) line (priority).** Evaluate the initialized classical obstruction's read on B's NOTE-21 class, at the stated jets and normalization, using the same source as A9 (partially corrected action through six waves with characteristic/contact tails; the soft legs kept in their curvature modules until all jets are taken; no inverse soft momenta). Verdict first: nonzero / zero / not well defined. **Check lower-choice dependence explicitly**: vary the compatible quartic/quintic/sextic choices with their transported tails (B11's argument covered only all-hard charts). If the read depends on lower choices, determine whether the dependence is a boundary in the global quotient or makes the read ill defined.
**A10.2** The same for the (3,2,1,0) line via B's dual read (NOTE 19), then (3,3,0,0) and (3,1,1,1) if time permits.
**A10.3** If any read is nonzero and lower-choice independent: write a NOTE at once, and state what the corresponding route-U anomaly read requires (soft background insertions, which numerator families, cost per your A9.2 kernels).

Exact arithmetic; independent replay. Data requests to B go via a NOTE (the controller relays). At most two heavy processes (an auditor may start on this computer).

## Deliverable
`outbox/REPORT-A-0010.md`, verdict on A10.1 first.
