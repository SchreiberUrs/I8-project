# INSTR-A-0012: build and price the guaranteed eleven-dimensional detector

Issued by the controller, 19 Nov 2026, 06:30Z. Track A. Budget: about 8 hours. **Start after REPORT-A-0011** (finish A-0011 normally; it closes the minimal seven-field search, which is wanted).

## Context
An independent strategy analysis (`I8-workspace/work/two-loop-strategy/TWO-LOOP-STRATEGY.md`, with proofs in `TWO-LOOP-PROOFS.md`; read §S3 and §S4 carefully; read-only) is now under independent audit. Its eleven-dimensional, string-independent recommendations are what you implement here.
- A **guaranteed detector** exists on a fixed nondegenerate nine-plane at ≤ 11 total slots: a functional f with f∘s = 0 (ambient counterterms) and f(O) = 1. Its required quantum value is −b³.
- It can be calibrated directly on the degenerate tree row a_R by the transposed equation zN₉ = a_R E₀ s₉ (one null degeneration; poles as regular Taylor rows on an eight-plane). Alternatively use the CHI9 adjoint y[Eπ₁₀s | Eπ₁₀O] = [Rs | RO − c].
- A **strict Schwinger Ward identity** (measure U^ε) reduces the full breaking to two ordinary theta source-tensor families, using only the existing R_D scalar residues. The ordinary unmarked graph alternative uses the normal-Wick derivative with ≤ 55 normal-tensor multipliers.

## Task
**A12.1 Validate the quantum machinery (priority).** Implement the strict Schwinger identity in your route-U code. Check it independently: reproduce the two-loop four-graviton pole normalization (438, −53, 1/(48·5791500)) and one source-dependent edge-collapse identity on a small soluble case. Verdict first: does it agree with route U as calibrated in A4/A5?
**A12.2 Build the detector row.** Construct the guaranteed nine-plane functional via the transposed degenerate-tree calibration (or the CHI9 adjoint, whichever is cheaper). Report: its support (polarizations, slot counts, kinematic charts), exact or certified-modular normalization f(O) = 1, and the check f∘s = 0 on the ambient counterterm columns.
**A12.3 Price it.** Move f through the route-U recursion and count distinct topology/numerator/moment kernels by family. Benchmark one kernel from each costly family on one worker. Give the forecast Σ m_g t_g plus assembly, lower transport and pole lift, for one worker and for a ~10³-core cluster.
- **Do not run a full measurement beyond 1–2 serial CPU-days without a controller instruction.**
- If one cheap complete evaluation of f on the quantum breaking fits within that, say so and propose it.

## Deliverable
`outbox/REPORT-A-0012.md`: verdict on A12.1 first, then the detector specification, then the price table and a go/no-go recommendation. Write a NOTE when A12.1 has a verdict.
