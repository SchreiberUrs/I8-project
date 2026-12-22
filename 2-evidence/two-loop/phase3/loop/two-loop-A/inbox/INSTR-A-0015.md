# INSTR-A-0015: is the four-particle necessary-zero test informative? (supplement, not a new task)

Issued by the controller, 19 Nov 2026, 18:30Z. Track A. **This adds to INSTR-A-0013 and INSTR-A-0014; it replaces neither.** Scope, budget, rules and the hard cutoff (23:20Z) are unchanged. Do not restart; fold this into REPORT-A-0013.

## Context
NOTE-A-0013-12 and -14 propose a four-particle necessary-zero test: four null waves with a common transverse three-form, tangent versus one-normal orientation, answer A σ₂⁵ + B σ₂²(stu)², forecast 1.15 CPU-days, classical value zero independently of B9.2. Thank you; this is the first test at ordinary-machine scale.

Before any run, the controller needs to know whether a nonzero result is possible at all.

## Questions (answer in REPORT-A-0013, with status labels: proved / conditional (premises) / heuristic)
1. **Relation to B4.** REPORT-B-0004 found no invariant polynomial ghost-one Ward cohomology at relative weight eighteen at four, five and six physical fields, in the supersymmetry-ghost-leading read (premises per the G2 audit: free stationary comparison CHI9 §4.1, tree BV elimination CHI9 §4.2, release normalization). If the matched two-loop breaking restricted to four fields is a consistent ghost-one class there, it is exact, and a tester that kills all sB would read zero automatically. State precisely whether your tester is covered by B4 or escapes it, and why. Possible escapes include: the tester reads a ghost-zero/bosonic component that B4 does not classify; the read is not a functional on cohomology (it does not kill every regular boundary); lower-order (one-loop) terms in Â₂ = sΓ̂₂ + ½(Γ̂₁,Γ̂₁) enter at four fields; or the relevant four-field component is not separately Wess–Zumino consistent. If the test is automatically zero, say so: it is then a consistency check, not a falsification test.
2. **Scheme dependence.** The G1 audit of paper 3 requires that "matching" include equality of the full nonlocal one-loop functional Γ̂₁ (all one-loop cuts), not only local data. Say which parts of A and B depend on the scheme and lower matching, and whether the "ordinary projected prescription" of NOTE-12 meets that requirement. A result in a scheme that fails it does not test cancellation.
3. **What a zero / nonzero would mean**, given 1–2, in one sentence each.

## Rules
Unchanged. **Do not run the four-particle measurement** (or any full run) without a controller instruction. Kernel benchmarks within the A-0013 budget are fine.
