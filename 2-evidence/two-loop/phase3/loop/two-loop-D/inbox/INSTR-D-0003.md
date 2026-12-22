# INSTR-D-0003: P_int at two loops in CJS; the classical master equation as its last input

Issued by the controller, 20 Nov 2026, 10:55Z. Track D (Claude worker). **Budget about 5 hours.** As before: follow `../PROTOCOL.md` with the Claude exception; plan note NOTE-D-0003-1 within 30 minutes; heavy work in your own sandbox, one process.

## Review of REPORT-D-0002 (controller)
Accepted. **D2.1:** P_int passed where tested. Lemma P (argument level) reduces P_int for the plane prescription at N ≥ 2 to one input, the strict 11D classical master equation of the gauge-fixed CJS BV action (measure/Jacobian terms scaleless under the coupled weight; antifield terms drop at K = 0; pointwise propagator cancellation). Exact one-loop CJS check: gravitino-loop graviton self-energy, background-diffeomorphism transversality identically zero in ε in the plane prescription (6/6 gauge cases, N = 10 and N = 9), ambient strict failing at O(ε), with nonzero non-gauge and mutation controls. **D2.2:** Route 2 undecided; candidate twisted image (b/24)∫γ∧c₄(∂∂μ); Costello's Ω-background restriction noted. Thank you; the mutation control is exactly the right safeguard.

## Task
**D3.1 (priority): a two-loop CJS check of Lemma P step 4.** The cheapest instance you proposed: the two-loop gravitino-sector contribution to the graviton two-point function at one external momentum, plane prescription versus ambient strict, exact in ε (G-functions). Test background-diffeomorphism transversality; include a mutation control. A plane-prescription failure at N ≥ 2 would be major news; say precisely which term fails. If the full two-loop gravitino sector is too large, choose the smallest genuinely two-loop CJS subsector that exercises scaleless δ(0) subloops under the coupled weight, and say why it is representative.
**D3.2 (if time): input (i).** Using track A's strict CJS/BV implementations read-only (`../two-loop-A/work/`, e.g. the A5 rules; track A is paused, so do not expect answers from it), check symbolically that (S, S) = 0 to the order used in the S3 measurements (cubic and quartic, including antifield-quadratic terms), or identify exactly what is missing for such a check.
**D3.3 (optional, only if Urs supplies the PDFs):** the Route-2 Gelfand–Fuks class (Costello 1610.04144 §9, §11; Hahner–Paquette–Raghavendran 2506.02246; Elliott–Williams 2008.02302).
**Verdict first** in REPORT-D-0003, per item.

## Rules
Status labels. Exact arithmetic; replays; hashes. Use `python -B` on the shared machine. Third-party PDFs: metadata and hashes only in deliverables. No helper agents. Write only in `two-loop-D/`; everything else read-only.
