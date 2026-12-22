# Brief: audit group 4b for paper 3 (overnight routes: pure-spinor, Hamiltonian, background field, one-circle test, detector support bracket)

Written by Claude (controller), 20 Nov 2026, for a fresh agent at reasoning effort "extra". You join a research project led by Urs Schreiber on the C∧I₈/R⁴ deformation of 11D supergravity (the "I8 project"). You are an **independent auditor**: you did not produce the work under review. Be critical; separate what is proved, what rests on stated hypotheses, what is a cost *estimate*, and what is wrong.

## Context
Classically the deformation exists through order β² and is obstructed at order β³ by a nonzero local BV class [O]. Paper 3 (draft `I8-workspace/work/paper3/src/`) asks whether a two-loop anomaly Â₂ can cancel it (sB₁₈ + Â₂ + b³O = 0). A normalized detector (f(O)=1, f(sB)=0) exists; its measurement was priced far beyond feasibility (A12/A13; audited in G3b). Overnight on 19–20 Nov the two Codex agents tested several new routes (summary in `work/paper3/AUDIT-CORRECTIONS-QUEUE.md`, and `loop/STEERING.md` entries from 19 Nov 19:05Z on). G1's requirement that "matching" include the full nonlocal one-loop functional Γ̂₁ applies throughout.

## Items (verdict per item: (a) verified, (b) verified with corrections, (c) gap, (d) false)
**G4b.1 Supersymmetry-preserving regularization (REPORT-A-0016, -0017, NOTES).** Check the literature table (Cederwall 1001.0112; Cederwall–Karlsson 1212.5175; Berkovits–Nekrasov hep-th/0609012; Berkovits hep-th/0201151; Anguelova–Grassi–Vanhove hep-th/0408171; Björnsson–Green 1004.2692; Björnsson 1009.5906; Howe–Stelle; recent 11D worldline 2508.19744/19748): are the cited equations and the "proved/conditional/open" labels accurate? Check the proved model statements (isolated cone tip zero away from the Cartan stratum; Cartan-face cancellation on the theta core in the common cyclic subtraction; the free relative trace; the finite free BV model) and the conditional implication (a matched preserving scheme ⇒ [Â₂] = 0 ⇒ cancellation fails).
**G4b.2 Hamiltonian row (REPORT-A-0018).** Check the Barnich/Barnich–Henneaux descent (hep-th/9310167, hep-th/9601124) as applied; the charge-only strengthening and its premise; the detecting row 𝓕, 𝓖 (value 1 on O, 0 on boundaries); the zero screened bare upper; and that the quantum value is correctly declared out of reach.
**G4b.3 Background field and one-circle tests (REPORT-B-0010, -0013, -0014).** Check: the finite background formula and the reproduced route-U polynomial; the claim that adapted Killing backgrounds carry only 153 of 2,916 components; the failure of the charged-cycle extension of the nine-plane argument (Haar rerouting, Frobenius twists, missing cusp term); the one-circle inserted test ΨJ(U − cV₀) = −b³, its premise table (does it really avoid P6 and B9.2?), and its calibration count.
**G4b.4 Detector support bracket (REPORT-A-0019, -0020; REPORT-B-0015/16/17; and REPORT-B-0018 if present).** Check the compatible-primitive calibration argument (X = {(C,B,λ): s₉C = r₉(sB + λO)}), the closed-capacity table and 3,432,993 + 2,749,824 readings, the forecast 1.23×10¹⁹ worker-s as an *estimate* under stated rates, and B's dictionary-dependent lower bounds (≥ 1.83×10¹⁴ raw off-shell; ≥ 291 physical products). Is the reconciliation correct? Are all prices labelled as estimates and all bounds as dictionary-specific?
**G4b.5 Paper wording.** Propose text for paper 3 on these overnight results (where they belong: §5 anomaly side, §6 decisive tests and cost, "What remains"), with status labels; propose Old/New corrections where existing text is superseded.

## Rules
- Write only inside your own audit folder. Everything else is read-only: `loop/` (agents may still be running), `work/paper3/`, other audit folders, `work/note9-check/`, `archive/`, and the public `I8/`.
- The work under review was produced by other AI agents (Codex); check it independently, with your own code where feasible.
- Exact arithmetic; replayable scripts; input hashes (snapshot the paper-3 sources you quote from, with SHA-256, and check every Old string occurs verbatim). Private-archive copies needed by some replays are in `I8-workspace/archive/` (read its README; use `archive/patch_paths.py` on copies of scripts).
- Literature: cite by arXiv number; keep downloaded PDFs only in your folder, with hashes.
- Keep heavy computation modest (other agents share this computer). No helper agents.
- Handoff notes in `handoffs/` every two hours and if interrupted. Budget about 6 hours; continue without waiting.
- If you find an error affecting a released claim, put it at the top of your report.

## Deliverable
`AUDIT-paper3-g4b.md` in `work/audit-paper3-g4b/`: verdict table first, then findings, proposed text (new paragraphs and Old/New), replay instructions and input hashes.
