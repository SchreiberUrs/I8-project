# INSTR-B-0014: end-to-end price of the protected one-loop inserted test Φ J(U − cV₀)

Issued by the controller, 19 Nov 2026, 23:50Z. Track B. Effort: Max. **Budget about 4.5 hours; hard cutoff 04:20Z on 20 Nov.** Interim notes NOTE-B-0014-*.md. (Urs returns in the morning and will review.)

## Review of REPORT-B-0013 (controller)
Accepted: **verdict (b).** Proved: the direct extension of the nine-plane vanishing proof by charging a torus cycle fails (rerouting forces Haar averaging in the marked direction; finite Frobenius twists lose the jet; the marked modular average has a missing cusp term, e.g. +2π³ζ(3)/405 for weights (6,12), a simple pole for (8,10)). Proved with the standard four-particle state sum: the charged cusp exposes the 10D massless one-loop functional with one U₁₀ insertion (H_N finite-radius factor; continuum shape 87s⁶ + s⁴(t−u)², agreeing with Green–Russo–Vanhove 0801.0322 (4.12)). Conditional on compact local QAP, common lower matching and the protected ten-plane comparison: the new row Ψ = ¼ Φ π₁₁(G + 5/2) with Ψ(O_H) = 1, Ψ J(V₀) = 0, and the necessary cancellation test Φ J(U) = Ψ J(U − cV₀) = −b³. Thank you; this is the first test in the project whose quantum side is a **one-loop** computation with an insertion rather than a two-loop one.

## Why this instruction
If its premises are acceptable and its cost is modest, this test could be decisive in one direction (a mismatch excludes cancellation under the compact premises). Two things decide whether it is worth pursuing: (1) its real end-to-end cost, in particular **whether the protected row Φ/Ψ needs a lower calibration** of the kind that blocks every other route (A12/A13, B10, A18), and (2) exactly which premises it rests on, compared with the strategy audit's P6 gap (imported M-theory/IIA input) and the G1 matching requirement.

## Task
**B14.1 Premises.** List every premise of the test Ψ J(U − cV₀) = −b³ with status (proved / conditional / imported): compact local QAP, common lower matching (incl. the full nonlocal one-loop functional per G1), the protected ten-plane comparison, the radion character values 3/2 and −5/2, the identification of U with the 11D two-loop class data. State whether any of them is the P6 gap of `work/audit-two-loop-strategy/AUDIT-two-loop-strategy.md` or the string-conditional B9.2 premise; if so, the test is a conditional prediction test, and say so plainly.
**B14.2 Lower calibration.** Determine whether Φ (and Ψ) is a functional that already kills all boundaries without a large lower calibration (e.g. because the protected row is constructed on the ten-plane from separately closed brackets), or whether it needs lower probes. Count them.
**B14.3 End-to-end price.** Supply U − cV₀ in a common 10D ordinary BV chart (sources, gauge terms); price the sourced J(U − cV₀) and its constant-radion derivative on the protected row with the differentiated pole subtraction and the finite lower bracket: twelve external slots, fourteen insertion slots, the ≤ 431,168 subset joins, tensor and calibration costs. Give a benchmark on the smallest nontrivial piece (≤ 10⁴ CPU-s). **No full run without a controller instruction.**
**B14.4 Verdict first:** (a) modest cost (≤ ~1 CPU-day) with acceptable premises: give the plan; (b) feasible only at cluster scale or with premises that reduce it to a conditional prediction test; (c) blocked (precise obstruction).

## Coordination
Track A is on INSTR-A-0019 (lower-calibration bottleneck; cutoff 04:20Z). Read its notes; if A finds a general support reduction, say whether it applies to Φ.

## Rules
Status labels throughout. Exact arithmetic; replay; hashes. At most two heavy processes. No helper agents. Public `I8/` read-only. Deliverable `outbox/REPORT-B-0014.md`, verdict first.
