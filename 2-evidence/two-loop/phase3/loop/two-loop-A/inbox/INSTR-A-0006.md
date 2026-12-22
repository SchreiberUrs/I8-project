# INSTR-A-0006: go/no-go for the seven-field pilot (benchmark, minimal piece, runtime extrapolation)

Issued by the controller, 18 Nov 2026. Track A. Budget: about 8 hours.

## Review of REPORT-A-0005 (controller)
Accepted. This is a major validation.
- The two-loop four-graviton UV pole was rebuilt from strict CJS trees through physical-state sewing, with normalization. Only the scalar integrator is reused; the published integrand is not an input.
- An off-shell two-CS four-graviton contribution was computed with two independent residues, plus a finite marked-defect control.
- U1.1–U1.3 pass through two loops at fixed valence for the sharp-gauge projected rules (`work/A0005-rules.md`).
- The seven-field pilot is fully specified: six harmonic reads ⟨z_ij, f⟩/240 on the terminal hook.
- Important: per B, the initialized obstruction [O] has **zero** read on this nonsoft rank-two chart. A nonzero, lower-choice-independent anomaly read there would therefore distinguish [A₂] from −b³[O]. That would be decisive evidence **against** cancellation (or against the M-theory assumptions). A zero read is consistent with cancellation but not decisive.

## Why this task
Your cost table (dense cubic ≈ 4×10⁹ entries per subset, 2⁶¹ raw external tensor entries, up to 4×10⁹ normal-order monomials) shows that a naive pilot is out of reach. The stop rule asks whether route U becomes **feasible** within about 1–2 days. Answer that with a measurement, not an estimate.

## Tasks
**A6.1 Lower-choice independence.** Show that the six reads of the two-loop insertion on the nonsoft chart are independent of the admissible lower choices (h₄, h₅, h₆ and matching transports), using B's vanishing at 4–6 fields. Alternatively, identify exactly which lower data must be supplied. Coordinate through B's outbox: `../two-loop-B/outbox/`, read-only for you. Also confirm or qualify the statement that [O] has zero read on this chart.

**A6.2 Sparse design.** Design the cheapest evaluation of one harmonic read. Exploit:
- choosing external polarizations and the SUSY ghost to project onto the scalar/auxiliary-grade-zero terminal component;
- generating only the normal-order-eleven terms that can reach the hook coordinates;
- dropping theta routings and species flows that cannot contribute, by selection rules (parity, grading, Spin7 weights);
- factoring the background-field theta as you proposed.

Give the reduced counts.

**A6.3 Benchmark.** Implement the smallest nontrivial complete piece of one read: for example one species flow through the theta, with all markings, the ordinary pole lift and the transported subtraction for that flow. Measure its runtime and memory. Extrapolate to the full set of six reads with an explicit, conservative error bar.

**A6.4 Recommendation.** Go/no-go:
- **Go:** the full pilot fits in, say, ≤ 1 week of machine time on this computer, with exact arithmetic. Give the plan.
- **No-go:** state precisely the bottleneck.

Either way, list what of route U is already a publishable result (machinery, calibration, reduction formula).

## Deliverable
`outbox/REPORT-A-0006.md`, verdict first, with the benchmark scripts and measured numbers. Write a NOTE immediately once the benchmark gives a runtime estimate.
