# Brief: audit group 4a for paper 3 (absolute nine-plane class; seven-field upper bound)

Written by Claude (controller), 20 Nov 2026, for a fresh agent at reasoning effort "extra". You join a research project led by Urs Schreiber on the C∧I₈/R⁴ deformation of 11D supergravity (the "I8 project"). You are an **independent auditor**: you did not produce the work under review. Be critical; separate what is proved, what rests on stated hypotheses (especially imported string/M-theory input), and what is wrong.

## Context
Classically the deformation exists through order β² and is obstructed at order β³ by a nonzero local BV class [O]. Paper 3 (draft `I8-workspace/work/paper3/src/`; status table §1.3) asks whether a two-loop anomaly Â₂ can cancel it (sB₁₈ + Â₂ + b³O = 0). Audits G1, G2, G3a are done (`work/audit-paper3-g1/`, `-g2/`, `-g3a/`); G3b covers the detector and its price. Queued corrections: `work/paper3/AUDIT-CORRECTIONS-QUEUE.md` (read it; it summarizes what happened overnight). The strategy audit's item P6 (imported M/IIA input) is in `work/audit-two-loop-strategy/AUDIT-two-loop-strategy.md`.

## Items (verdict per item: (a) verified, (b) verified with corrections, (c) gap, (d) false)
**G4a.1 The absolute nine-plane class (REPORT-B-0009 §B9.1–B9.2, NOTES B-0009-23…30).** Check the definition of the absolute plane complex; the claim that the 262 released ten-wave reads fail as an absolute separator (exact rank-262 certificate; independently rechecked by track A in A-0019); and the conditional absolute zero (rational regular nine-plane primitive) with its premises (tadpole-free perturbative type-II circle S-matrix, fixed-radius factorization, scalar soft identity, ζ(3)-irrationality descent, lower physical matching, return to ordinary BV). Classify each premise; confirm or refute that the result is a conditional prediction of P6 type and not evidence. Propose text for paper 3's empty placeholder in `sec:absolute` (`sec-classical.tex`).
**G4a.2 The seven-field upper bound.** The released bound dim H¹_rigid(7) ≤ 1472 (public `I8/2-evidence/CLAIMS.yaml` item `open-chi9`; CHI9-SEVEN) was found to rest on a broken argument: `work/note9-check/REPORT-note9.md` (fresh Claude agent), then `loop/two-loop-B/outbox/ALERT.md`, `REPORT-B-0011.md`, `REPORT-B-0012.md` (rotation invariance of all 403 corrections; nonmembership certificate ℓ(Φ_hook) ≢ 0; 258 symmetric columns of weight 22 instead of 20; P3 degree-ten row over Q). B then gives a new undressed bound **≤ 542** under fixed-six-plane, five-plane section, hard-pair and normal-extension comparisons (contact ranks 19+126+119+228+161 = 653 at two primes). Check: (i) that the original proof is indeed broken, and exactly where; (ii) the new 542 argument (rank-nullity for Y → H, ambient counts ≤ 403 and ≤ 2231, value ranks 774 + 672, the 653 certificate, the premises); (iii) whether 1472 and 756 really follow; (iv) B's proposed public wording. This affects a **released** claim: report it at the top.
**G4a.3 Paper wording.** Seven-field section (`sec-seven.tex`), status table rows, abstract, "What remains". Propose Old/New corrections consistent with G4a.1–2 (they supersede the G2 wording on 1472 in the queue).

## Rules
- Write only inside your own audit folder. Everything else is read-only: `loop/` (agents may still be running), `work/paper3/`, other audit folders, `work/note9-check/`, `archive/`, and the public `I8/`.
- The work under review was produced by other AI agents (Codex); check it independently, with your own code where feasible.
- Exact arithmetic; replayable scripts; input hashes (snapshot the paper-3 sources you quote from, with SHA-256, and check every Old string occurs verbatim). Private-archive copies needed by some replays are in `I8-workspace/archive/` (read its README; use `archive/patch_paths.py` on copies of scripts).
- Literature: cite by arXiv number; keep downloaded PDFs only in your folder, with hashes.
- Keep heavy computation modest (other agents share this computer). No helper agents.
- Handoff notes in `handoffs/` every two hours and if interrupted. Budget about 6 hours; continue without waiting.
- If you find an error affecting a released claim, put it at the top of your report.

## Deliverable
`AUDIT-paper3-g4a.md` in `work/audit-paper3-g4a/`: verdict table first, then findings, proposed text (Old/New; the `sec:absolute` text; proposed `open-chi9` wording for Urs), replay instructions and input hashes.
