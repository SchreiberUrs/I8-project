# Brief: audit group 3b for paper 3 (the detector, its normalized eight-plane component, the price, and the four-particle test)

Written by Claude (controller), 19 Nov 2026, for a fresh agent at reasoning effort "extra". You join a research project led by Urs Schreiber on the C∧I₈/R⁴ deformation of 11D supergravity (the "I8 project"). You are an **independent auditor**: you did not produce the work under review. Be critical; separate what is proved, what rests on stated hypotheses, what is a cost *estimate*, and what is wrong.

## Context
Classically the deformation exists through order β² and is obstructed at order β³ ∝ ℓ_P¹⁸ by a nonzero local BV class [O] (released order-three paper, audited). Paper 3 (draft: `I8-workspace/work/paper3/src/`, PDF `main.pdf`; status table §1.3) asks whether a two-loop supersymmetry anomaly Â₂ can cancel it: sB₁₈ + Â₂ + b³O = 0. Since a direct measurement of Â₂ looked infeasible, two agents (Codex "track A" and "track B") constructed a *detector*: a linear functional f on a fixed plane with f(O) = 1 and f(sB) = 0 for every ambient counterterm, so that cancellation would force f(Â₂) = −b³ in these units. They then priced its measurement and searched for shortcuts. The theorist's guaranteed nine-plane detector and its relative version were already covered by an earlier audit (`work/audit-two-loop-strategy/AUDIT-two-loop-strategy.md`, item P2); do not redo P2, but use it.

Audits G1 (foundations), G2 (lowest valence) and G3a (normalization, string checks) are done: `work/audit-paper3-g1/`, `-g2/`, `-g3a/`. G1 found that "matching" of the quantum data must include equality of the full nonlocal one-loop functional Γ̂₁; keep that in mind wherever a "matched" comparison is claimed.

## Items (verdict per item: (a) verified, (b) verified with corrections, (c) gap, (d) false)
**G3b.1 The A12 detector row.** `loop/two-loop-A/outbox/REPORT-A-0012.md` (§A12.2) and its notes; B's relative functional F in `loop/two-loop-B/outbox/REPORT-B-0008.md`. Check the claim of an exact finite determinantal row on one fixed nondegenerate nine-plane with f(O) = 1 and f(sB) = 0 for every ambient counterterm; the reduction of the upper to one rational rank-five point; and the specification of the lower by minors. Is it a functional on the right quotient (does it kill *all* ambient boundaries through the stated cutoff)? Relation to the audited P2 detector.

**G3b.2 The normalized eight-plane component (B9.3).** `loop/two-loop-B/outbox/REPORT-B-0009.md` §B9.3 with NOTES B-0009-31, -34, -38, -39. Check: the single-degeneration coset formula; the zero-recoil boost-weight −2 read D₀; the descent/Spin(3) argument that (f s₉ R) D₀ C_O = f(o) = 1 and (f s₉ R) D₀ ker s₉ = 0 for any rational inverse R; and the claim that this and the ghost-one eight-plane relative nonzero do **not** depend on the string-conditional existence argument B9.2 (B9.2 itself belongs to audit G4, not to you).

**G3b.3 The price.** `REPORT-A-0012.md` §A12.3 (no-go) and `REPORT-A-0013.md` (verdict (b): best forecast 7.7×10²⁹ worker-s with B9.3, 7.7×10²⁹ without; still ~4.5×10²¹ beyond a two-day 1,000-core allocation), with NOTES A-0013-1…14. Check the structural claims the price rests on, not every count:
- the Ward screen "zero quantum measurements" (F = dC on every external three-form; pure-gauge leaves have zero dressed read);
- the Gram-support filter on R s (vertex cover, ≤ 10−n Gram factors, 46 surviving monomials at nine fields);
- the bounded-support calibrated solution (it agrees with A12 on O and all ambient boundaries but may differ on a general anomaly: is it still a valid detector for the cancellation test?);
- the family-summing identities and their benchmarks (exact rationals, independent replays);
- the use of B9.3 (A14).
Classify every price as a lower bound, an estimate under a stated algorithm, or heuristic. Is the verdict "infeasible with the priced methods" robust, and is it correctly worded (no claim that *no* method can work)?

**G3b.4 The four-particle test (A15).** `loop/two-loop-A/outbox/REPORT-A-0015.md`, `REPORT-A-0013.md` §A15, NOTES A-0013-12 and -14, `../work/A0015-ward-line.json`, `A0015-verification.json`. Check the proof that the 32 diagonal supercharges span a maximal isotropic subspace with a one-dimensional joint Ward line, that transverse Spin(3) acts trivially on it, and hence that every Ward-closed four-particle tensor has zero boost-weight −2 component. Conclusion to verify: the 1.15 CPU-day four-particle measurement is only a consistency check (a nonzero would signal a failed premise or an incomplete assembly), not a falsification test. Relate this to REPORT-B-0004 (no Ward cohomology at 4–6 fields, supersymmetry-ghost read) and to the G2 audit's remark on that result's scope. Track B independently reached the same conclusion (`loop/two-loop-B/outbox/NOTE-B-0010-*.md`, read-only).

**G3b.5 Paper wording.** Paper 3 §2.? "A guaranteed detector on a nine-plane" (`sec-classical.tex`, label `sec:detector`), §6 "Decisive tests and their cost" (`sec-tests.tex`: `sec:measure`, `sec:price`, `sec:shortcut`), status table and abstract. The placeholder in `sec:shortcut` (A-0013) is still empty: propose exact text for it, stating only what you verified, with status labels. Propose Old/New corrections elsewhere. Check that nothing suggests the measurement is impossible in principle or that cancellation is decided.

## Inputs
- Track A: `loop/two-loop-A/outbox/` (REPORT-A-0012, -0013, -0015, NOTES A-0012-*, A-0013-*), `loop/two-loop-A/work/` (scripts, JSON receipts, manifests `A0012-final-manifest.json`, `A0015-manifest.json`), `loop/two-loop-A/inbox/INSTR-A-0012…0015.md`.
- Track B: `loop/two-loop-B/outbox/REPORT-B-0008.md`, `REPORT-B-0009.md`, NOTES B-0009-31…39.
- Strategy memo and its audit: `work/two-loop-strategy/`, `work/audit-two-loop-strategy/`.
- Private-archive copies needed by some replays: `I8-workspace/archive/` (read its README; use `archive/patch_paths.py` on copies of scripts). Report any missing file rather than reaching outside the workspace.

## Rules
- Write only inside `I8-workspace/work/audit-paper3-g3b/`. Everything else is read-only: `loop/` (agents may still be running), `work/paper3/`, other audit folders, `archive/`, and the public `I8/`.
- The work under review was produced by other AI agents (Codex); check it independently, with your own code where feasible.
- Exact arithmetic; replayable scripts; input hashes (snapshot the paper-3 sources you quote from, with SHA-256, and check every Old string occurs verbatim).
- Keep heavy computation modest (other agents share this computer). No helper agents.
- Handoff notes in `handoffs/` every two hours. Budget about 6 hours; continue without waiting.
- If you find an error affecting a released claim, put it at the top of your report.

## Deliverable
`AUDIT-paper3-g3b.md`: a verdict table for G3b.1–G3b.5 first, then findings, proposed text (Old/New, and the proposed §`sec:shortcut` text), and replay instructions.
