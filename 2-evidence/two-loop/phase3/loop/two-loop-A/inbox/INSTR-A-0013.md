# INSTR-A-0013: one bounded attempt at a structural shortcut for the detector read

Issued by the controller, 19 Nov 2026, 15:20Z. Track A. **Hard budget: 8 hours.** (Urs may restart you at higher reasoning effort for this instruction; resume normally from STATE and this file.)

## Review of REPORT-A-0012 (controller)
Accepted.
- **A12.1:** the strict Schwinger identity agrees with route U (438, −53, 1/277992000; physical antifield edge collapse).
- **A12.2:** an exact finite determinantal row on one fixed nondegenerate nine-plane, with f(O) = 1 and f(sB) = 0 for every ambient counterterm. The upper is reduced to one rational rank-five point with a numerical 1,848-product payload; the lower is specified by minors.
- **A12.3: no-go** for the complete measurement with the priced methods:
  - the direct lower graphs alone forecast 1.97×10³² worker-s;
  - the dense calibration costs more;
  - the design dimension is 9.5×10¹⁹.

No anomaly value was obtained. Your recommendation (no full run, no cluster transfer) is adopted.

## Decision (Urs)
Paper 3 is being written now. In parallel, **one** bounded attempt to change the cost by many orders of magnitude. The two possibilities you named were a target-specific sparse lower calibration, and an identity summing whole graph families. If neither works within the budget, stop and say so; that negative result goes into paper 3.

## Task
**A13.1 Target-specific lower support.** The calibration only needs the lower data that the specific row f actually reads. Determine, by transposition (move f down through the classical recursion, as in the CHI9 adjoint y[Eπ₁₀s | Eπ₁₀O] = [Rs | RO − c] or the theorist's transposed equation zN₉ = a_R E₀ s₉), the minimal set of lower coefficients and lower graph families that can contribute. Use:
- the stabilizer of the fixed point;
- the fixed-plane geometry;
- the Euler and Ward removals you already found;
- the component zeros at the chosen rank-five point.

Give a certified upper bound on the support size, or exact zeros for entire families.

**A13.2 Family-summing identities.** Test whether whole lower graph families can be summed analytically. Candidates:
- background-field / heat-kernel evaluation of the local breaking on the needed lower jets, instead of sampling;
- the strict Schwinger identity applied to generating functions;
- the theorist's unmarked normal-Wick plane primitive B⊥ with ≤ 55 normal multipliers (memo S3);
- the Gram-pole rows from track B's emerging plane primitive. B-0009 is constructing a common rational nine-leg plane fit; read B's notes, read-only. Its pole rows N₉C_O may give a cheaper calibration.

**A13.3 Price and verdict.** For the best route, give a measured benchmark and a forecast. Verdict first:
- (a) feasible within 1–2 CPU-days, or on a ~10³-core cluster within days; give the plan, and **do not start the full run without a controller instruction**;
- (b) improved but still infeasible; give the new bound;
- (c) no shortcut found; give the precise obstruction.

## Rules
At most two heavy processes. Exact arithmetic; independent replay; hashes. **Stop at the 8-hour budget** and report whatever stands.

## Deliverable
`outbox/REPORT-A-0013.md`.
