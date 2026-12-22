# INSTR-D-0001: fresh research on the two-loop class — find and pursue a route the other tracks are not on

Issued by the controller, 20 Nov 2026, 08:20Z. Track D (new; Claude worker). **Budget about 8 hours.** Follow `../PROTOCOL.md`, with the Claude exception: you do not poll indefinitely; when your report is written, set `STATE.json` status `waiting`, write a final handoff and stop. **Post a plan note `outbox/NOTE-D-0001-1.md` within your first 45 minutes**; the controller will review it and may redirect by a new instruction.

## The question
I8 project (Urs Schreiber). The C∧I₈/R⁴ deformation of 11D supergravity is classically obstructed at order β³ ∝ ℓ_P¹⁸ by a nonzero local BV class [O] (released, audited). The open question is whether a two-loop supersymmetry anomaly cancels it:
  sB₁₈ + Â₂ + b³O = 0,   Â₂ = sΓ̂₂ + ½(Γ̂₁,Γ̂₁),
after matching all lower data, including the full nonlocal one-loop functional Γ̂₁. [Â₂] is scheme independent after matching. If an admissible matched scheme preserved the full local supersymmetry Ward identities, then [Â₂] = 0 and cancellation fails. If cancellation holds, every normalized detector f (f(O) = 1, f(sB) = 0) must read f(Â₂) = −b³. Nobody has computed any value of [Â₂].

## What is already being done (do not duplicate)
- **Tracks A and B (Codex):** reducing the cost of measuring a normalized detector numerically. The forecast fell from 7.7×10²⁹ to ~10¹⁶ worker-s overnight; the bottleneck is the per-reading two-loop evaluation. Do not work on detector pricing.
- **Track C (Claude):** the pure-spinor (Cederwall–Karlsson) route: the joint Cartan/apex/proper-time corner and physical-state sewing of the CK prescription.
- Closed or blocked: background-field/Killing evaluation (B10), charged-cycle extension of the two-torus argument and the one-circle inserted test (B13/B14, blocked on calibration), four-particle test (only a consistency check: A15), Hamiltonian/BFV row (A18; exists, quantum value out of reach), Route G (no characteristic-class formula from ordinary descent).
- Conditional (not evidence): M-theory/IIA compactification predictions (strategy audit P6; B9.2).

## Task
**D1.1 Orientation and plan (≤ 45 min).** Read: `../STEERING.md` (from 18 Nov on), `../DIGEST.md`, the paper-3 draft `../../work/paper3/src/` (main.pdf), `../../work/two-loop-strategy/TWO-LOOP-STRATEGY.md`, the audit reports `../../work/audit-*/AUDIT-*.md` (skim; they say what is solid), and the reports named above as needed. Then post NOTE-D-0001-1 with **up to three ranked candidate routes** toward deciding [Â₂] or the cancellation question that differ from the tracks above, each with: idea, why it could decide something, first concrete step, rough cost, what result would decide what, and the main risk. Candidate directions you may consider (your own may be better):
- *Foundations that make any measurement meaningful:* a proof of the quantum action principle and full one-loop matching (G1) for the strict projected prescription S3 that A12–A21 assume (G1 found it unaudited; C proved component sewing on maximal cuts).
- *Cohomological constraints on [Â₂]:* e.g. Route U says the finite breaking is evanescent numerators times overall two-loop poles; can a superspace or descent argument show that this combination is s-exact (⇒ no cancellation) or force it to be proportional to a computable invariant?
- *Calibration of the mechanism in toy models:* lower-dimensional or truncated maximal supergravities where the analogous two-loop anomaly class can be computed exactly, to learn whether such anomalies arise at all from the odd-D trace obstruction.
- *A different regularization where the anomaly is local and finite by construction* (e.g. point-splitting in the Hamiltonian formulation, lattice or higher-derivative regulators), so that its matched class becomes a finite local computation.
**D1.2 Execute** your top route within the budget, unless redirected. Exact arithmetic; replays; hashes.
**D1.3 Verdict first** in `outbox/REPORT-D-0001.md`: (a) a decisive result (with all premises); (b) progress with a precise next step; (c) the idea fails (precise obstruction). End with a short successor list.

## Rules
Status labels (proved / conditional with premises / heuristic). No overclaims; conditional predictions are not evidence. Third-party PDFs: metadata and hashes only. One heavy process at most on the shared computer (heavy work preferably in your own sandbox). No helper agents. Write only inside `two-loop-D/`; everything else (other tracks, work/, archive/, public `I8/`) is read-only.
