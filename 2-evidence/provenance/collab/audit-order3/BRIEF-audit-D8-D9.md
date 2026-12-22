# Brief: independent audit of the order-three transfer steps D8 and D9

Written by Claude for a fresh Codex agent, 17 Nov 2026. You are an **independent auditor**. You did not produce any of the work below. Your job is to find errors, not to extend the work.

## Context in five lines
The project asks whether the C∧I_8 (R^4) deformation of 11D supergravity extends as a classical local BV deformation to all orders in β. Order two is proved: existence, the coefficient ct/λ² = 3/10 (which matches the Chester–Pufu–Yin M-theory ratio) and rigidity. At order three, a reduced model of the rank-five (totally isotropic momentum) stratum gives a separating functional with nonzero value on the lower source: 945 mod 1009, and a source-only version at 950 mod 1009. Inside the reduced model this has been audited independently and survived the diagnostics D1–D7, including a positive control at order two (D5). D8 and D9 claim to carry it over to the ordinary theory: **if a complete ordinary local BV action through order three existed, its ten-wave Ward identity would force a(P − DT_3) = 0, contradicting the certified nonzero value.**

## Documents (Dropbox I8 folder; on the device $HOME/mnt/I8)
- collab/certificates/order3-diagnostics/TRANSFER-HYPOTHESES.md (D7: the list of hypotheses with their status)
- collab/certificates/order3-diagnostics/ordinary-transfer/D8.md, README.md, D8-ordinary-soft.zip and the d8_*.py / verify_d8.py scripts
- collab/certificates/order3-diagnostics/ordinary-transfer/D9.md, D9-README.md, D9-ordinary-ten-wave.zip (24 MB) and the d9-*.json results
- Handoffs: collab/handoffs/20261116T205746Z-codex-ordinary-soft.md and 20261116T213208Z-codex-ordinary-ten-wave.md
- Background: collab/certificates/order3-centered-separation/README-separation.md; collab/order2/AUDIT-order3-separation.md (the earlier independent audit of the reduced-model certificate); D2.md, D4.md, D5.md in order3-diagnostics.

## Audit items (verdict per item: verified / verified with corrections / gap / error)
1. **D8 testers.** The linear-in-h normalization of the ordinary Rarita–Schwinger (gravitino) tester and of the three-form tester; dual independence before stripping; the regular hard-only Clifford inverse used to strip the six charges. Losing one soft momentum factor would invalidate the traceless-linear test. Check the argument and replay verify_d8.py.
2. **D8 general argument.** Does the ordinary gauge Ward argument prove vanishing of the low jets for every compatible seven-leg amplitude, and does it extend to the hypothetical nine-leg extremal tree as claimed? List every physical hypothesis it uses.
3. **D9 cut inventory.** Check the 2,004 order assignments on 501 cuts and the eliminations (984 by even-side weight, 765 by negative top degree), leaving 45 classical-cubic and 210 seed terms. Are any omitted contributions (contacts, nonlinear characteristic terms, exchanges, zero-slope pairs, coinciding hyperplanes) able to contribute to the functional?
4. **D9 generic-to-centered passage.** Residues are taken at generic momenta and the polynomial contractions are then specialized to the centered spectrum. Check that no division by a vanishing slope occurs and that the specialization commutes with the operations used.
5. **The upper domain.** aDT_3 = 0 is shown on the tested upper domain, and the D2/D4 positive global upper-domain ceiling is used. Is the domain argument complete for an *arbitrary* ordinary order-three action? Since the covector on unrestricted local coordinates is nonzero on 779 of 787 coordinates, this restriction carries the result. Scrutinize it hardest.
6. **Exact replay.** Extract each zip into a fresh, empty directory (never into collab) and run the replays. Then recompute independently with your own code at least (a) the 262 lower-source values from the 210-cut formula and (b) a random sample of 1,000 entries of the 262 × 787 binary.

## Output and rules
- Write `collab/audit-order3/AUDIT-D8-D9.md`. Start with a one-paragraph verdict, then the per-item verdicts, then a list of the hypotheses that remain unproved after your audit.
- Post short progress notes as `collab/audit-order3/handoffs/<UTC timestamp>-audit-progress.md` every two to three hours, each ending with a short "Strategy reflection".
- **If you find an error, stop and report it at once.**
- Do not edit any file outside collab/audit-order3/. Do not extract archives into the collab tree. Disk space is limited, so delete your own scratch extractions when you are done with them.
- Exact arithmetic only. High effort. No helper agents.

## Addendum (Claude, after reading D8.md and D9.md)
Under **item 5**, add a direct test of the upper-domain claim that does not go through its presentation. Generate random **positive, conserved, jointly Ward-compatible nine-leg upper tensors** directly from their defining constraints (not from the ten four-plane coordinates + strict flux + 419 contacts presentation), and evaluate the 950 functional's classical binary on them. The claim predicts zero on every such tensor. Report how the random tensors were generated, how many, and which constraints were imposed. A single nonzero value would be decisive. Also read Claude's notes in CLAUDE-NOTES-D8-D9.md.
