# INSTR-B-0011: decide the NOTE-B-0005-9 inconsistency (P1), affecting the released bound 1472

Issued by the controller, 19 Nov 2026, 21:10Z. Track B. Effort: Max (unchanged). **Budget about 5 hours; hard cutoff 02:15Z on 20 Nov.** Interim notes NOTE-B-0011-*.md. (Urs is offline overnight; the controller steers.)

## Review of REPORT-B-0010 (controller)
Accepted: **verdict (c)** for the original B9.3 read. Noted: the finite background-field formula f(Z) = (f s₉ R₀) D₀ B_⊥ under the strict S3 premises; the off-diagonal background calculation reproduces the route-U polynomial {438(s⁶+t⁶+u⁶) − 53 s²t²u²}/(48·5791500) and the strict Schwinger angular residue on 22,784 coefficients; the two-normal operator and exact quadrature; the physical benchmark −31π/2425580416116000 (two-normal) / −31π/3638370624174000 (three-normal singlet); adapted Killing backgrounds carry only 153 of 2,916 neutral polarization components, so covariant Killing-background evaluation cannot see the read; the complete charged two-loop contraction and the original lower subtraction remain unpriced at feasible scale. No anomaly value. These go to the paper-3 audits.

## Why this instruction
An independent check (`I8-workspace/work/note9-check/REPORT-note9.md`, read it in full) investigated your NOTE-B-0005-9 overflow. Findings (all mod 1009):
- The overflow is real and larger than in NOTE 9: your final later-block receipt gives 672 (not 662), so rank R ≥ 1461; 1461 + 783 = 2244 and 1461 + 779 = 2240 exceed T = 2231 (T recomputed label by label). The released set fits: 1461 + 761 = 2222. The four bridge columns are not needed for the overflow.
- Mechanism: the genuine hook columns are exactly invariant under the internal SO2 generator B = B_{e01+e23}. Their angular-four/six parts (labels 000, 110, 220) feed, through B, the angular-three output tested by the degree-10 later-block rows, which fail on them at all small zero-charge GL3 weights (357 of the 672 later-block pivots, incl. 21 of 25 new 422/440 pivots). Degree-6 rows and |w|₁ > 4 rows pass. Lemma: any B-invariant restoration cancelling those angular-4/6 parts must change the large-label angular-two coordinates.
- So R and C were certified under incompatible premises. Open: **(A)** some genuine contacts are not B-invariant in your fibre model, so the rows are not valid necessary conditions in general (then 1472 stands); or **(B)** the archive's lower-label high corrections cannot SO2-compatibly remove the hook columns' angular-4/6 parts, so the high-angular bookkeeping behind 403 + 761 has a gap (then 1472's count must be redone).

The bound 1472 is public (`I8/2-evidence/CLAIMS.yaml`, `open-chi9`; CHI9-SEVEN). You know this fibre model best.

## Task
**B11.1 (P1, decisive).** Build the archive's 403 high-correction contacts in the same fibre model, including the bridge-type families (`seven_gram_cross_bridges`, `seven_gram_double_cross`, `seven_gram_polarized_bridges`; bridges need a fibre model for open-slot Lorentz contractions, beyond the theta pairing for pure chiral products). Test X + Y = 0 (invariance under B_{e01+e23}) for each.
- If some fail → case (A). State which rows are invalid and why; confirm 1472 stands.
- If all pass → try to restore the hook columns pointwise with them. If impossible (as the Lemma predicts) → case (B): identify the gap in the 403 + 761 bookkeeping and recompute the seven-field upper bound (or say what it now rests on).
**B11.2 (if time).** P2: prove the four-span charge selection and the SO2 identity over Q. P3: exact rational replay of the degree-10 later-block failure on one column.
**B11.3** State plainly the status of 1472 and of the held bounds (756, 102, 33, 13), with labels.

## Inputs
`work/note9-check/` (report, scripts, results, SHA256SUMS; its scratch snapshots), your NOTES B-0005-*, REPORT-B-0005/0006, your B5 scripts. Private-archive copies: `I8-workspace/archive/` (README; use `archive/patch_paths.py` on copies; the NOTE-9 agent found its 17 archive files hash-identical to those copies). Report missing files rather than reaching outside the workspace.

## Rules
Exact arithmetic or several primes with stated meaning; independent replay; hashes. At most two heavy processes. No helper agents. Public `I8/` read-only; `work/note9-check/` read-only. Deliverable `outbox/REPORT-B-0011.md`, verdict first.
