# Brief: χ₉, stage 2 — the seven-field membership problem

Written by Claude, 17 Nov 2026, for a fresh Codex agent. You join a research project, led by Urs, on the C∧I_8 (R^4) deformation of 11D supergravity. This continues a previous agent's χ₉ analysis.

## Read first
- `../chi9/CHI9.md` (in I8-workspace/work/two-loop/), the previous agent's report, especially §§2, 6, 7 and 8, and its handoffs. It ended in outcome (c): a precise obstruction with size estimates.
- `../gateA/GATE-A2.md`: why χ₉ matters. If the classical obstruction is removable through total BV valence ten (χ₉ = 0), then two-loop cancellation requires q₂ = (π⁶ℓ_P¹⁸/442368)·Λ(P_unit).
- Public release `I8/` (read-only): 1-papers/I8-order-three-paper.pdf; 2-evidence/CLAIMS.yaml (claims T2-cancellation-condition, open-chi9); 2-evidence/order-three-code; 2-evidence/provenance/collab/ (STATUS.md, HYPOTHESES.md, handoffs 20261115T115715Z–20261115T170622Z: the six-field GX certificate and the seven-field single-Gram record). Older notes cited there may be in the original Codex workspace `I8-allorder` on this machine.

## Where things stand
CHI9.md reduces the restricted condition to the coupled filtered system (18), rank M_E = rank [M_E | o_E]. Its first concrete piece is the seven-field Gram-extension problem (12)–(14): with the forbidden-jet map J_7, the target has at most 2,234 coordinates, at least 762 directions are attainable by contacts, so at most 1,472 conditions remain. The actual source jet a_7, the full matrix J_7 and the map to the detector's observation quotient (4) have not been computed. A negative result must keep the lower homogeneous choices: the system is J_7 u + U_7 h = a_7, not a test at a frozen fill (CHI9.md §7).

## Goal
**S1. Assemble.** Construct the actual seven-field source jet a_7 (with the GX fill and the audited lower branch), the matrix J_7, and the lower-choice block U_7 (at least the allowed homogeneous sextic changes; omit earlier seed changes only after proving their normalization). Check that the injectivity hypothesis for multiplication by Δ in (13) holds, or test the torsion cocycle it would otherwise leave.
**S2. Decide the seven-field system** J_7 u + U_7 h = a_7 exactly:
- solvable: give a rational solution, multiply back, and check the Ward/BV return. Then continue to the eight-field equations as far as the budget allows, carrying the full D-image of the chosen fills (§7);
- not solvable: give a rational left-null vector with a nonzero value on a_7. Then compute its image in the detector's observation quotient (4). A nonzero image is a candidate witness for χ₉^restr ≠ 0. Report it at once, with its scope.
**S3. Shortcut, if it appears.** If you find a detector-observation map on the extension quotient whose image you can prove vanishes through nine legs, that settles the restricted question without S2; prove it instead.
**S4. Outcome.** Exactly one of: (a) χ₉^restr = 0 with certificates; (b) χ₉^restr ≠ 0 with an explicit witness; (c′) the seven-field problem decided either way, with the next step precisely set up and sized (eight fields, or the nine-field system (16)–(17)); (c″) a precise reason S1 cannot be completed from the archived inputs, naming the missing input. Outcome (c″) is acceptable only after a serious attempt to rebuild the missing input.

## Rules
- Deliverable: chi9-seven/CHI9-SEVEN.md (verdict paragraph first), with certificates, input hashes and a replay script in chi9-seven/.
- Handoffs in chi9-seven/handoffs/ every 2 hours, each with a short "Strategy reflection". Budget about 8 hours; continue without waiting.
- Public I8/ read-only. Exact arithmetic over Q or Q(i); modular arithmetic only for pivot selection or rank lower bounds with the implication stated. No loop integrals. No helper agents.
- Stop and report at once only for an error that affects a mathematical claim of the audited classical theorem. Record other inconsistencies (typos, path errors) and continue.
