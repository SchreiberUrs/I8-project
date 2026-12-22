# INSTR-A-0019: the common bottleneck — the lower calibration of the detector

Issued by the controller, 19 Nov 2026, 22:50Z. Track A. Effort: Max. **Budget about 5.5 hours; hard cutoff 04:20Z on 20 Nov.** Interim notes NOTE-A-0019-*.md; post a short plan note (NOTE-A-0019-1) within the first 30 minutes. (Urs returns in the morning and will review.)

## Review of REPORT-A-0018 (controller)
Accepted: **verdict (b).** Proved under local generalized-auxiliary equivalence: Barnich descent identifies the ordinary class with the Hamiltonian pair cohomology; a normalized Hamiltonian detecting row exists (𝓕(O) = 𝓖(O) = 1, zero on all Hamiltonian boundaries), and under the regular total-constraint presentation the **charge-nilpotency anomaly alone** gives a necessary test (q_ch = −b³ in common normalization). The bare cubic Weyl contraction has zero screened upper read across 6,543,582 placements. The matched quantum value is out of reach: the lower calibration (dense block ~10³⁵ bytes) and the renormalized constraint products on the calibrated lower probes remain; a formal two-loop cocycle λO is not excluded by the known Ward equations and the one-loop cut. Thank you.

## Why this instruction
Every formulation tried so far ends at the same wall: A12/A13 (graph sum, 7.7×10²⁹ worker-s; lower support ~6×10¹⁷), B10 (background field: "the original lower-data subtraction" unpriced), A18 (Hamiltonian: lower calibration ~10³⁵ bytes). The upper reads are now cheap or even zero. **The lower calibration — the part of the detector that kills the lower components of ambient boundaries sB, and the quantum measurements on those lower probes — is the bottleneck.** Its minimum support for the actual target is unknown (A13, A18 both say so). This instruction attacks it directly.

## Task
**A19.1 Minimum support: upper or lower bound.** For the normalized target (f(O) = 1, f(sB) = 0 for all ambient B through the cutoff), determine the minimum number of lower probe coordinates any such detector needs, or a good lower bound on it, or a dramatically smaller construction. Ideas to test (yours may be better):
- choose the upper kinematics/plane so that the lower components of sB vanish identically there (special kinematics where lower-point structures degenerate, e.g. null or collinear configurations, plane/normal choices, Gram-degenerate strata as in your A13 Gram filter), so the calibration becomes trivial or tiny;
- use the class equation's valence descent (rigid H¹ modulo the lower-change image L) to trade lower calibration for a quotient computed once, classically;
- replace "calibrate against all lower ambient boundaries" by a functional on a smaller complex that is quasi-isomorphic (e.g. a minimal model / homotopy transfer of the local BV complex at this weight), so that the lower part is absorbed analytically;
- a lower bound argument (e.g. via the rank of the residual Ward matrix restricted to any functional with f(O) ≠ 0) would also be valuable: it would show the detector approach cannot be made cheap.
**A19.2 Quantum lower measurements.** Whatever the classical calibration, the quantum side must evaluate the matched breaking on the lower probes. Identify which of those quantum lower reads are determined by already-known lower data (one-loop, Ward restoration, B4-type vanishing at 4–6 fields, the 7-field results) and which genuinely need a new two-loop computation. Count the latter.
**A19.3 Verdict first:** (a) a detector with small lower support (state size and price, benchmark; no full run without controller instruction); (b) improved but still large (new numbers); (c) a lower bound showing the detector approach is inherently expensive (state it with premises); (d) undecided.

## Coordination
Track B is free to pursue its own strategy (INSTR-B-0013); read its plan note and avoid duplicating it. Your strategies 2 (joint corner trace) and 3 (little-group sewing) remain on file for Urs.

## Rules
Status labels (proved / conditional with premises / heuristic). Exact arithmetic; replay scripts; hashes. At most two heavy processes. No helper agents. Public `I8/` read-only. Deliverable `outbox/REPORT-A-0019.md`, verdict first.
