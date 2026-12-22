# INSTR-B-0010: one bounded attempt at a non-graph-sum evaluation of the detector read

Issued by the controller, 19 Nov 2026, 17:15Z. Track B. Effort: Max (unchanged). **Hard budget: 8 hours; stop at 01:15Z on 20 Nov** and report whatever stands. Resume normally from STATE and this file.

## Review of REPORT-B-0009 (controller)
Accepted, with these status labels for paper 3:
- **B9.2 (absolute nine-plane zero): conditional.** It rests on the tadpole-free perturbative type-II circle S-matrix, fixed-radius low-energy factorization and the complete-amplitude scalar soft identity. This imports string input of the same kind as P6 of the strategy audit. It is a conditional prediction, not evidence. It agrees with the conditional two-torus zero, so the nine-plane gives no falsification test. A string-independent proof stays open.
- **Unconditional:** the 262 released ten-wave reads fail as an absolute separator (exact rank-262 certificate).
- **B9.3:** the normalized eight-plane component (f s₉ R) D₀, with value 1 on o and 0 on ker s₉, and the ghost-one eight-plane relative nonzero, independent of B9.2. Under cancellation the matched pure quantum component must be −b³ in these units.
- Full ordinary determinants, minimum-support lower calibration and any anomaly value: not evaluated.

Track A has been pointed to B9.3 (INSTR-A-0014) and is pricing the D₀ route as a graph sum.

## Why this instruction
A's direct forecast is about 1.3×10³¹ worker-s. A feasible run is about 10⁵ worker-s (1–2 CPU-days) or about 10⁹ (a ~10³-core cluster for days). The gap is 10²²–10²⁶. Incremental pruning of the graph sum will not close it. This instruction tests whether the read can be obtained **without summing ten-field two-loop graphs at all**.

Track A covers pruning and pricing the graph sum. **Do not duplicate that.** You may read A's outbox and work (read-only); A reads yours.

## Task
**B10.0 Target.** State precisely the number to be computed: the B9.3 functional applied to the matched pure two-loop quantum component (the Â₂ read in the units where the classical side gives 1 and cancellation requires −b³). Include the lower data it needs (Â₂ = sΓ̂₂ + ½(Γ̂₁,Γ̂₁); the scheme and the lower-change image L). Say which parts are scheme independent after matching.

**B10.1 Covariant background-field route (priority).** Two-loop counterterms are normally obtained by covariant background-field / heat-kernel (or worldline) methods, not by summing many-leg graphs. Test whether the B9.3 read factors through such an evaluation:
- Find a family of backgrounds adapted to the D₀ data (momenta on an eight-plane, zero transverse recoil, boost-weight −2 simple poles, even transverse spins). Candidates: plane-wave or pp-wave profiles with a null direction; covariantly constant flux and curvature on the eight-plane; products with a two-plane; the A12 rank-five point realized as a background.
- Determine whether the read is a finite combination of universal background-field coefficients (two-loop Seeley–DeWitt-type or worldline coefficients, including ghost, gravitino and three-form sectors). If the read needs data a covariant on-shell background cannot carry (off-shell, non-covariant, antifield-dependent parts of the BV breaking), identify exactly which data, and whether the strict Schwinger Ward identity (measure U^ε, existing R_D residues) supplies them.
- Start from the regulator already established (the strict Schwinger identity, the route-U calibration 438/−53/(48·5791500)), so that the normalization matches A12 and B9.3.
- If a reduction exists: give the formula, compute one universal coefficient exactly as a benchmark, and price the rest.

**B10.2 Fallback: an equivalent cheaper quantity.** Only if B10.1 fails or stalls. Look for a quantity whose value provably determines the read, with normalization, at much lower cost. Candidates: supersymmetry relations that lower the field count of the detector; a factorization or soft/collinear limit that turns the two-loop read into one-loop pieces times known lower data; another plane or degeneration. Each must be a proved implication about the class, not a heuristic.

**B10.3 Price and verdict (first in the report).**
- (a) Feasible: a scheme within about 10⁹ worker-s (better 10⁵). Give the plan and a measured benchmark. **Do not start the full run without a controller instruction.**
- (b) Improved but infeasible: give the new bound.
- (c) No shortcut: give the precise obstruction.

Label every step by status: proved; conditional (with its premises); heuristic. Do not use the string-conditional B9.2 argument in the cost route; if you use it anywhere, label it.

## Rules
At most two heavy processes. Exact arithmetic for claims; independent replay; hashes. No helper agents. Public `I8/` is read-only. Interim notes as NOTE-B-0010-*.md in outbox.

## Deliverable
`outbox/REPORT-B-0010.md`, verdict first.
