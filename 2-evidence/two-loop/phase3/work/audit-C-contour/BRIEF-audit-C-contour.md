# BRIEF: independent audit of track C's contour reading (the CK Ward-word boundary term)

Controller of the I8 project, 21 Nov 2026, 09:45Z, at Urs's request. Auditor: a fresh Claude agent. **Budget about 4–5 hours.** Write only in `work/audit-C-contour/`. Everything else is read-only: `loop/`, the other `work/` folders and the public `I8/`. No helper agents. Replays run in your own sandbox: copy C's scripts there, never run them in C's folder, and do not disturb track C.

## Why this audit, and why now
Track C tests whether the Cederwall–Karlsson (CK) pure-spinor regularization preserves supersymmetry at two loops. The test asks whether the Cartan-boundary terms of the Ward words of the regulated trace vanish. If they all vanish (CK admissible), then [Â₂] = 0 and the two-loop anomaly cannot cancel the classical obstruction of the I8 project.

C's line now rests on a chain of readings, and C has corrected itself twice:
- REPORT-C-0005, item 2 was withdrawn (an index-position bug);
- REPORT-C-0009/0010 computed off-contour data;
- REPORT-C-0011's two readings were superseded by NOTE-C-0012-1.

C has just found that sector m = 7 is the first where a boundary term is allowed by order counting (NOTE-C-0012-2). The next step is an exact computation of that boundary datum. Before effort goes into it, the reasoning that **defines what is computed** should be checked independently.

## Sources (read-only)
- `loop/two-loop-C/outbox/`: REPORT-C-0001 … REPORT-C-0011, and REPORT-C-0012 when it arrives (expected about 11:15Z); notes NOTE-C-0001-3, NOTE-C-0008-2, NOTE-C-0011-2, NOTE-C-0012-1, NOTE-C-0012-2.
- `loop/two-loop-C/work/`: C's scripts, JSON outputs and manifests C0001–C0012.
- `loop/two-loop-C/inbox/`: the instructions, for context.
- `loop/STEERING.md` (from 20 Nov on) for the controller's reviews.
- The paper-3 draft, `work/paper3/src/`, for the class equation and Proposition 3.4.
- Track A's notes on the Cartan residue (A0016, under `archive/` or `loop/two-loop-A/`), as cited by C.
- Literature (Cederwall–Karlsson arXiv:2305.19898, Karlsson, Berkovits–Guillen arXiv:1703.05116), as needed. If you need a PDF you cannot fetch, name it in your report.

## Items
Give a verdict per item: **confirmed** / **confirmed with corrections** (list them) / **error found** (with its consequence).

1. **The defect formula.** δ₀(Ω) = −∫J(Ω) = −Res_{u=0} ∫|t|^{2u}(r·∂_λ̄ t̄ / t̄) Ω (REPORT-C-0001 item 2; NOTE-C-0001-3; NOTE-C-0012-1).
   - Check its derivation from CK's regulated λ-integration and its premises.
   - Check in particular whether E₀'s analytic regulator (the u-continuation) is a legitimate stand-in for CK's actual prescription. If it is not, say what CK's prescription gives instead, and whether terms with b < 0 then matter (the cutoff scheme E_c).
2. **The decoupling lemma** (REPORT-C-0005 C5.1, premises P1–P4). Is the argument correct, and is P4 (STr_reg of a Q-commutator equals the boundary functional) actually established for CK's regulator?
3. **The contour** (REPORT-C-0011 item 1).
   - The Euclidean non-minimal contour λ̄ = λ*, and the partner λ̄(s) = e₃₁ + s e₂₄ (s = t̄) of λ(t) = e₀ + t e₇, given C's antidiagonal spinor pairing.
   - The chart Jacobian s⁶ (`C0011_jacobian.py`).
4. **The selection rule and the reading** (REPORT-C-0011 items 2–3; NOTE-C-0012-1).
   - The angular rule a − b = −5 and the u-residue forcing b = 0, giving the datum ĝ_{−5,0}.
   - The claim that poles of any order in t enter one coefficient through the volume t⁴dt.
   - The pinned-r prescription (one r along r·∂_λ̄ t̄, plus a factor 1/t̄) against the unpinned computations of C8–C11.
5. **The supersymmetry localization and the parity rule** (REPORT-C-0008 item 1; REPORT-C-0009 C9.2). Check the proofs, and replay `C0008_susyward.py` and `C0009_parity.py` at one prime.
6. **The legs vanish on the Cartan cone** (REPORT-C-0009 C9.1(a)). Check the argument (the ideal is preserved by every operator that reaches a leg) and replay `C0009_cartan_legs.py`.
7. **The order counts on the contour.**
   - Replay at least one of the pinned or unpinned s-order runs (m = 4, or E1), and, if feasible, the m = 7 (E3) order count of NOTE-C-0012-2.
   - Check that the coordinate t̄-order 7 − m follows from the flat s-order and the s⁶ Jacobian.
8. **Scope.** Do C's current conclusions follow? These are: "no E₀ residue from m ≤ 6", and "m = 7 is the first sector where one is allowed". What does a nonzero m = 7 datum, or a vanishing one, imply for admissibility, given that full admissibility also needs every Ward word, the angular and Cartan integrals, the two-loop measure and the comparison premise?

## Deliverable
`work/audit-C-contour/AUDIT-C-contour.md`:
- verdicts first, per item;
- then details, replays (commands, outputs, hashes) and corrections;
- end with a short list of what C should change before computing the m = 7 datum.

**If you find an error that invalidates C's current target** (what ĝ_{−5,0} is or how it is read off), write `work/audit-C-contour/ALERT.md` at once, before finishing the rest.

## Rules
- Status labels: proved / verified (exact arithmetic, primes stated) / conditional (premises) / heuristic.
- No overclaims.
- Third-party PDFs: equation numbers and short fragments only; do not copy them into the workspace.
- One heavy process at a time.
