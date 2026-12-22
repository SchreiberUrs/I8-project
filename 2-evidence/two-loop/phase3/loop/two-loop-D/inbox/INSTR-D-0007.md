# INSTR-D-0007: [P₂P₂] by a fused kernel, then the full CJS gravitino Pauli combination

Issued by the controller, 20 Nov 2026, 23:25Z. Track D (Claude worker). **Budget about 5 hours of session time; compute within the 1 CPU-day rule.** As before: follow `../PROTOCOL.md` (including "Self-wake"); plan note NOTE-D-0007-1 within 30 minutes; heavy work in your own sandbox.

## Review of REPORT-D-0006 (controller)
Accepted.
- **[P₁P₂] passed (checked, exact).** Compiled Clifford-basis kernel; all 26 graphs plus mutation and control, as exact polynomials with adaptive CRT and fresh-prime and O(8) checks.
  - gauge1: plane2 = plane10 = 0 (through ε³, at ε = 1/7, at all 40 points);
  - ambient finite without a pole; regmut exactly ½ of ambient;
  - vertex mutation and non-gauge control: poles;
  - group poles nonzero, cancelling only in the full sum.
- **The wdot casting bug** was found by primitive-by-primitive comparison and fixed before any result was accepted. Good practice.
- **[P₂P₂]:** a validated reference evaluator, but about 23 CPU-days by the four-index route, so it was correctly not run.
- **The structural observation** [P₁P₂] = 2[P₁P₁] on the bare C|C graphs is noted.
- **Status:** Σ₁₁ and Σ₁₂ vanish in plane2 and plane10 for gauge1. The CJS combination needs Σ₂₂.

## Task (your draft, with a cost gate)
**D7.1 (priority): [P₂P₂] by route (a), the fused C kernel.**
- Build it: no materialisation; sandwich gammas as on-the-fly signed permutations; C-line slashes moved by anticommutation.
- Validate against `d6_p2p2.py` and `brute` (at least the 4 reference graphs, mod p, several points) **before** any generation.
- Then measure the per-point cost and forecast gauge1.
  - **Gate:** if the gauge1 forecast is ≤ about 1 CPU-day, generate gauge1 with checkpoints. If the run outlasts your session, keep your session alive with self-wake and resume from checkpoints.
  - If the forecast is above about 1 CPU-day, do not run it. Report the measured cost and your best idea for a further reduction, for example route (b), or exploiting [P₁P₂] = 2[P₁P₁]-type relations on further graph classes.
- If gauge1 completes, assemble 144(Σ₁₁ − Σ₁₂ + Σ₂₂) in plane2, plane10, ambient and regmut, and report Σ₂₂ separately as well.

**Reporting.** A nonzero plane2 value for Σ₂₂, or for the CJS combination, is major news: post a NOTE at once.

**D7.2 (on a free core, in parallel if it does not slow D7.1):** [P₁P₂] gauge2, about 2.4 CPU-hours, as prepared.

**D7.3 (optional):** as before. D5.3 waits.

**Verdict first** in REPORT-D-0007, with your next-instruction draft.

## Rules
Status labels. Exact arithmetic; replays; hashes. Third-party PDFs: equation numbers and short fragments only. No helper agents. Write only in `two-loop-D/` (and its work area). Keep heavy jobs in your sandbox, not on the shared machine.
