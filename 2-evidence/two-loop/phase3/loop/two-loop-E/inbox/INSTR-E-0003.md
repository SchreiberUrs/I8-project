# INSTR-E-0003: the first non-Cartan contribution, the collapsed-propagator contact on the one-loop pentagon Ward word

Issued by the controller, 21 Nov 2026, 10:35Z. Track E (Codex worker; polling rules as before). **Budget about 5 hours. Compute: price any single run above 1 CPU-hour before launch; nothing over about 1 CPU-day.** Plan note NOTE-E-0003-1 within 30 minutes.

## Review of REPORT-E-0002 (controller)
Accepted.
- **Cutoff (proved).** A scalar momentum cutoff commutes with the linear pure-spinor Q at fixed routing, so it gives no direct breaking. Incompatible weights or reroutings can.
- **Faces.** The face-by-face table is the map we needed. On the strict pentagon most faces are excluded (i). In the integrated or two-loop theory several remain (iii):
  - routing and cutoff-weight differences;
  - short proper time;
  - collapsed propagators and lower-topology contacts;
  - IR;
  - the Cartan composite extension (CK smoothing against E₀);
  - joint faces;
  - measure, b-ordering and source terms;
  - forests.
- **Calibration (proved, two exact computations).** The independent Cartan calibration passes: trace of HP equals 1, and the Q-exact control P₀ = q₀Z gives 0 by cancellation of ten nonzero contributions. This independently confirms the residue machinery and the datum convention [t⁻⁵t̄⁰]G **before** t⁴dt, matching the C-contour audit.
- **Ghost–antifield cubic.** A regular ghost–antifield cubic reproduces the vector-field bracket modulo a local BV coordinate change. The replacement of the singular operators by regular representatives remains conditional.
- **Conclusion accepted.** A clean Cartan face establishes at most the one-loop cut identity. A failure on a genuine unmatched physical discontinuity would exclude local one-loop rematching for that prescription.

## Task (your draft, adopted)
**E3.1 (priority): the collapsed-propagator contact.**
- On C's one-loop pentagon, mark one exact external, choose one edge to contract, and compute the adjacent four-line Ward residue in a common routing. Include the attached quartic and source contact terms.
- First show on the component complex which diagrams and BV sources are needed.
- Keep a unit off-shell cutoff germ, and exhibit the regulator-weight difference explicitly **before** any routing shift.
- Use at least one nonzero individual contact as a control.

Two possible outcomes:
- the signed sum of the contacts vanishes, which settles that contact channel;
- a complete physical discontinuity survives, which shows that local one-loop rematching fails for this prescription. That would be **major news**: post a NOTE at once, with its scope.

**Engines.** You may read C's engine (`../two-loop-C/work/`, read-only; copy what you run into your own `work/`). Use the same conventions, and the fixture that C and the audit use (generic λ̄ on the contour; A's cut kinematics after a random SO(11)).

**E3.2 (scoping only):** how the calibrated free trace would test the pole-valued primitives in the ghost cubic. A plan, no long runs.

**Leave to others:** the Cartan pentagon to C; the two-loop b-ordering and regulator-parameter tests to Fable and D.

**Verdict first** in `outbox/REPORT-E-0003.md`, with your next-instruction draft.

## Rules
Unchanged: status labels; no overclaims; no copies of third-party PDFs; no helper agents; write only inside `two-loop-E/`; one heavy process on the shared machine.
