# INSTR-A-0016: does an admissible supersymmetry-preserving two-loop regularization exist? (pure-spinor route)

Issued by the controller, 19 Nov 2026, 19:05Z. Track A. Effort: Max (unchanged). **Budget: about 8 hours; hard cutoff 03:30Z on 20 Nov.** Interim notes as NOTE-A-0016-*.md. Urs is offline overnight and has delegated steering to the controller.

## Review of REPORT-A-0013 and REPORT-A-0015 (controller)
Accepted.
- **A13: verdict (b).** Reordered detector 7.7×10²⁹ worker-s (with or without B9.3), from 1.97×10³² at A12; still ~4.5×10²¹ beyond two days on 1,000 cores. The bottleneck is the lower calibration count (~10¹⁷–10¹⁸ coordinates), not graph evaluation. The Ward screen, the Gram-support filter, the bounded-support construction and the family-summing identities are noted. No anomaly value.
- **A15:** the four-particle Ward line forces both coefficients to vanish for any higher anomaly (conditional on full one-loop matching and Ward restoration). The 1.15 CPU-day test is a consistency check, not a falsifier. Your correction of NOTES 12/14 is appreciated. Track B reached the same conclusion independently.
- These go to the G3b audit of paper 3. The graph-sum route stays closed: **no further pricing of the detector graph sum.**

## Why this instruction
Paper 3 records (strategy audit P7): if a regularization of pure CJS preserves the full local supersymmetry Ward identities exactly (in the admissible, matched sense), then [Â₂] = 0, and since [O] ≠ 0 cancellation fails. [Â₂] is scheme independent after matching. So the question "is there an admissible supersymmetry-preserving two-loop scheme?" decides a lot **without any 10-field graph sum**:
- if such a scheme exists, cancellation is excluded (under the stated premises);
- if every such construction fails at an identifiable point, that point localizes where a nonzero anomaly can come from, which may make its computation far cheaper than the detector.

Your REPORT-A-0001 (§A2.0, table row "Pure-spinor BV") already named this route and what it must control; it was never pursued.

## Task
**A16.1 Survey and precise status.** For the 11D pure-spinor superfield formulation of supergravity (Cederwall and collaborators, incl. Cederwall–Karlsson 1212.5175 nonminimal loop prescription), pure-spinor superparticle/worldline loop computations in 11D (Björnsson–Green, Björnsson; Berkovits; Anguelova–Grassi–Vanhove), the Berkovits–Nekrasov regularization of the λλ̄→0 singularity, and superspace power counting (Howe–Stelle and successors): determine whether any of them supplies, **through two loops in D = 11**, a regulator that
1. preserves the full nonlinear local supersymmetry (not only rigid or linearized);
2. is local and admits a quantum action principle with an admissible BV/Slavnov structure (sources, antifields, gauge fixing);
3. can be matched to the project's lower data, including the full nonlocal one-loop functional Γ̂₁ (G1 audit requirement) and the order-β data;
4. compares to ordinary component BV (the pure-spinor cohomology vs the CJS BV complex at the relevant ghost numbers and weight).
Give, for each item and each formalism, status: established in the literature (cite arXiv id, equation), conditional, or open. Do not store third-party PDFs in deliverables; record URLs and hashes.

**A16.2 Where it can break.** Identify the exact points where an anomaly could survive: e.g. singular pure-spinor strata (λλ̄→0) and the loop order/ghost number at which the nonminimal measure needs regularization in 11D; contact terms in {Q,b} = □ and the R^a, T identities; absence of a complete off-shell gauge-fixed action; the odd-D trace obstruction found by the project (B3/A3: tr V = ±32 vs 0; does an intrinsically 11D pure-spinor regulator evade it?). For each, say whether it can produce a local ghost-one breaking at weight 18 at two loops, and with which field content.

**A16.3 Verdict (first in the report).**
- (a) An admissible supersymmetry-preserving two-loop scheme exists (proved, or with precisely stated premises): then state the consequence for cancellation, with all premises and status labels.
- (b) A concrete obstruction: describe the localized breaking (e.g. a boundary or collision term) and whether its contribution to the B9.3/A12 normalized read can be computed far more cheaply than 10²⁹ worker-s. If so, give a plan and a benchmark. **No full run without a controller instruction.**
- (c) Undecided: the precise open point, and the smallest calculation that would decide it.

## Coordination
Track B is on INSTR-B-0010 (covariant background-field/heat-kernel evaluation of the read). Do not duplicate that; you may read B's notes. B9.3's normalized component and your A12 row remain the targets.

## Rules
Status labels throughout (proved / conditional with premises / heuristic). No overclaims. At most two heavy processes; this is mainly a theory task. Exact arithmetic for any numerical claim; replay scripts; hashes. No helper agents. Public `I8/` read-only. Deliverable `outbox/REPORT-A-0016.md`, verdict first.
