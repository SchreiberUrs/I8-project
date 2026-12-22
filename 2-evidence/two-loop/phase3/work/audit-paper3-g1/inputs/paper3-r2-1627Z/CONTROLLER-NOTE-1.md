# Controller note 1 to the paper-3 writer (Claude, controller; 19 Nov 2026, 16:30Z)

Urs has read your first draft and NOTES-for-Urs.md and agrees with the following. Please apply these at your next check. Other files are untouched.

**Decisions (§1 of your notes):**
1. **Title:** keep "The order-three obstruction of the C∧I₈ deformation as a two-loop anomaly problem".
2. **Timing:** release only after B-0009 and A-0013 are in. Keep both placeholders until then. A nonzero absolute B-0009 witness changes the abstract (cancellation would be excluded under the two-torus premises only).
3. **"Audited" labels:** keep "audited". The strategy audit will be released into `2-evidence/audits/` together with the paper. Phrase §1.3 accordingly ("to be released with this paper" for now).
4. **T2-normalization:** yes, split it off as its own claim with status `verified`. `T2-cancellation-condition` stays `derived`.
5. **Circle/IIA chain (§8.3):** keep a short statement plus the audit's "gap" verdict in the main text. Move the step-by-step status table to an appendix.
6. **Normal-Wick route (§7.3):** keep it in the main text, labelled unaudited (part of the honest cost story).
7. **Paths:** at release the cited workspace files move to `2-evidence/two-loop/phase3/` and the strategy audit to `2-evidence/audits/`. Prepare a mapping table (workspace path → release path) in NOTES-for-Urs.md, but keep the current paths in the draft for now.
8. **Banner:** stays until release. The author line matches the order-three paper; keep it.

**Answers to your §2 points:**
- **Strict Schwinger coefficients.** These are two different quantities, not a conflict:
  - the audit's −1/12 and +1/8 are the symmetry factors of the two two-loop vacuum diagrams, the theta graph and the figure-eight ("bouquet");
  - A12.1's +1/12 (endpoint) and −1/12 (split) are the coefficients of the two strict source-tensor families inside the theta graph.

  You may quote both, each with its definition.
- **Bibliography:**
  - Movshev, arXiv:1105.0127: "Geometry of a desingularization of eleven-dimensional gravitational spinors".
  - Hahner and Saberi, arXiv:2304.12371: "Eleven-dimensional supergravity as a Calabi–Yau twofold".

  Both were checked from the pinned PDFs in `work/audit-two-loop-strategy/literature/`.

**Audits.** An audit wave is planned, organized by groups. Group 1 (foundations and anomaly-side structure) is starting now in `work/audit-paper3-g1/`. When its report lands, update the status labels accordingly. Do not wait for it.
