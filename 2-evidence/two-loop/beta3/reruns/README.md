# Reruns for revision 15 of the β³ existence article

These are the computer-assisted steps that Appendix E of the article says were replayed or regenerated, rerun on 22 December 2026 for revision 15. Every run read the public research record and changed nothing in it. `RUNS.tsv` lists each run with its command, exit status, result and time. `outputs/` holds the standard output and standard error of each run; the standard output is what was compared, byte for byte, with the archived log. `SHA256SUMS` covers every file here.

## Environment

Linux on x86-64, two cores, 15 GB of memory. Python 3.13.18 with assertions enabled, NumPy 2.5.3, SymPy 1.14.0, SciPy 1.18.1, python-flint 0.9.0 (installed for R237 only), GNU g++ 13.3.0 with C++17, GMP 6.3.0. No network or cluster was used. `env.txt` records the start time and machine.

## Inputs

* **P**: the 66 releases of `2-evidence/two-loop/beta3/record/`, each unpacked into its own empty folder and checked against its `SHA256SUMS`, as siblings under one parent. Six of the seven releases being added in revision 15 (R22, R133, R135, R137, R195, R197) were added to P for the row marked so; the seventh, R44, is needed by no replay.
* **The article checks**: `2-evidence/two-loop/beta3/checks/`, with the hard-coded path `/home/claude/P` changed to the parent above, as that folder's README allows.
* **The comparison archives**: QC, QC-PW and QC-JR, from `2-evidence/two-loop/quantum-comparison/record/`, each extracted fresh.

## Results

* **Archived-data replays.** All the replays named in Appendix E match their logs: R21 units, R223 frame, the six R218 scripts, R221 path, corner, direct and short, R207 dual and bound, R222 reduced, defect, lift, direct and strict, R26 contact check, R219 structure/verify/history low-wave checks, three219 and euler219, R205 ranks205 (793 s), R16 `upper/replay.py --compare`, R20 `sign/trace.cpp` rebuilt with GMP at k = 8, 9, R222 lower222, and R237 common237.
* **One replay needs the record additions.** R220 `history/units220.py` stops at an assertion on the 66 public releases alone: it requires R135 `contact/SLOPE.md`. With the seven additions present it runs and matches its log.
* **R222 default `check.py`** passes: archive pins, signed boundary products, rank, degree and cut records. Its full replay (`--full`) needs seventeen predecessor releases that are not in the public record (R62, R63, R66, R67, R74, R75, R104–R112, R136, R196). It was not repeated; every R222 script was rerun separately instead.
* **Regenerations from original inputs.** The affine integer evaluation (`I8_AFFINE_INTEGER=1`, 30 min) reproduces the stored panel, with raw digest `0953f291…` as recorded in R222 `history/EVALUATION.md`. The lift (`I8_RERUN_LIFT=1`) matches. All 21 ten-charge contraction groups were rebuilt from the original implementation and compared with the stored integers with `--compare`, which passes and prints output identical to `structure/direct222.log`. To use both cores, the groups were built by three builder runs: one for ten groups, and two for the remaining eleven, which I stopped by hand once each group had been completed by one of them. `RUNS.tsv` records these two runs as stopped by hand, with exit 143 and no recorded exit respectively, and the partial file of the interrupted group was discarded. The R208 measurement panels (`READINGS208=first,old,fresh,olddual,freshdual`, 18 min) match `transfer/readings208.log`.
* **Article checks.** All eleven scripts match their logs. `ham_rel.py 2 4 6 8 10` takes seconds, not long as the earlier README said; it was not rerun before. `indep_check.py` differs only in its two timing lines.
* **Comparison archives.** QC `verify.py --replay` verified the manifest and seven seals and replayed all 35 programs, each passing. A documented compiler warning (`-Wreturn-type` in `r06/noether/higher.cpp`, via `r07/coverage`) appeared. QC-PW `P04/dictionary/check.py`, QC-JR `check.py` and QC-PW `P01/real/check.py` (the phase check of the companion's Prop. 3.4(e)) match their logs.

A successful replay checks arithmetic and finite certificates. It does not check the comparison and spanning arguments or the analytic results, which are mathematical inputs proved in writing, and the physical identifications are not mathematical statements.
