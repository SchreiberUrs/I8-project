# s3-over-Q: evidence for the S3 note

Evidence for `../../../1-papers/I8-two-loop-S3-note.pdf`, *Can twisted supergravity settle the curvature corrections of eleven-dimensional supergravity? A first exact two-loop test* (claims `T2-S3-*` in `../../CLAIMS.yaml`), released 30 November 2026 [date to be set at release].

**Result.** On the 262 released tests, the orientation-2 read A₂ = X₂/4 of the twisted model's two-loop theta sums (all five shape signs +; registered in Addendum 05, after the first-prime readout) satisfies N·A₂ = (9/512)·N·P over Q; all 31 proportionality conditions hold. *Proved, given the trust base* T1 (the frozen modular code computes the specified sums), T2 (provenance of the four collections) and T3 (static inputs). A statement about the finite fixture, not a proof of cancellation in M-theory; the physical reading is conditional and a necessary condition only (note, §3 and §7).

## Layout

This folder mirrors the project workspace, so every path cited in the note and in PROOF-S3 works here unchanged. Files written for the release, which the workspace does not have: this README, `work/proof-over-Q/run-p1-p4/replay-step4b.sh` (see Replay), `FOLLOW-UP-PLAN.md`, `LITERATURE-CHECK.md` and `audit/`.

| Path | Contents |
|---|---|
| `work/proof-over-Q/` | PROOF-S3, its sealed draft, and `run-p1-p4/`: the transcripts of the final run of 30 November (`TRANSCRIPTS.sha256`) and `replay-step4b.sh` |
| `work/strategy/agent-B/stages/package-v1.1/`, `…/package/` | the frozen package (v1.1; v1.0 used at the first prime) |
| `work/s3-run/`, `work/s3-run-p2/`, `work/s3-run-p345/`, `work/s3-run-p345/p4/` | the four collections, readouts, manifests, run records, controller instructions and checks |
| `work/s3-run-p345/staging/` | the sealed staging used at p₃ and p₄ (detectors, goldens, preflight checks) |
| `work/char0/`, `work/audit-parent/`, `work/crt-consumer-G1/`, `work/orientation/`, `work/placement-check/`, `work/classical-sign/` (with G1's replay scripts in `scripts/`) | the reports cited for the proof, their COMMIT seals and replay code |
| `work/orientation/outbox/`, `work/orientation-F/`, `work/calibration-F/`, `work/link-term/`, `work/audit-units/`, `work/physical-reads-G2/`, `work/physical-reads-F/` | the sealed determinations behind the target value (note §3): reports, COMMIT seals and the replay scripts they name |
| `work/strategy/agent-B/checks/`, `work/audit-twisted/replay/d9/`, `archive/Codex/I8-allorder/night-rank4/` | the static inputs (T3) |
| `work/twisted/shared/`, `work/audit-units/` | the preregistration and its addenda, the status addenda, the comparisons behind the target value |
| `work/strategy/agent-B/stages/rows_000.json`, `rows_131.json`, `rows_200.json` and `pi1/rows_*.json` | inputs of `work/orientation/check_calibration.py` (`rows_000.json`) and of `work/orientation/check_orientation.py` (all) |
| `FOLLOW-UP-PLAN.md` | the plan note for the follow-up computation of the link term (note §1.1, §7.3): a plan and forecasts, not results |
| `LITERATURE-CHECK.md` | the record of the literature check behind the note's statement on earlier tests of the twisted theory (note §1.1) |
| `audit/` | the release auditor's three reports and findings, with the lines on ongoing blind work withheld, and one erratum (`audit/WITHHELD.md`) |

## Replay

Follow §8 of the note (commands with explicit paths, tested on a copy of this folder) or §5 of `work/proof-over-Q/PROOF-S3.md`, from the folder `work/`. Every command runs through the wrapper `one` (one core, niceness 19): char0's scripts refuse to run otherwise. Python 3.10 with numpy; `python-flint` 0.9.0 only for step 4b; `gcc` only for the package self-test.

- **Step 4b (p₄).** `bash proof-over-Q/run-p1-p4/replay-step4b.sh <certificates.zip> <fresh output folder>` rebuilds the p₄ detector and reads R4. It reads only from this folder and writes only into the output folder it is given (never into `proof-over-Q/run-p1-p4/`). `<certificates.zip>` is the release's `order-three-code/certificates.zip` (from `work/`: `../../../order-three-code/certificates.zip`; SHA-256 a66f69e4…). The operator record `run-step4b.sh` next to it ran the same commands on the workspace.
- **p₂ units.** The 6,720 p₂ unit files are packed as `work/s3-run-p2/results/units-67108837.tar.gz`. Step 3x of note §8 unpacks it into your output folder and checks the unit lines of `work/s3-run-p2/results/SHA256SUMS` there, and the 25 other lines in place; nothing is written into this folder.
- **Line endings.** A few seal files were written with Windows line endings; check them with `tr -d '\r' < X | sha256sum -c -`. `work/s3-run/results/s3_result.sha256` names the runner's output folder `OUT/`; compare its hash with `s3_result.json` directly. Sixteen seal files name their files relative to a folder other than their own; check each from that folder: from `work/`, the eight `.sha256` files of `work/twisted/shared/` (preregistration and status addenda); from `work/char0/`, `outbox/CLASSICAL-VERIFY.sha256` and `outbox/FOUR-PRIME-VERIFY.sha256`; from `work/placement-check/`, `outbox/AUDIT-FILES.sha256`; from `work/s3-run-p345/staging/`, `work/char0/outbox/PREP-staging-2.sha256`; from `work/s3-run-p345/staging/package-v1.1/`, `work/placement-check/frozen/SHA256SUMS` and the three `work/s3-run-p345/staging/preflight/calibration_*.sha256`.
- **Records.** Operator logs and operator scripts (`run-proof-s3.sh`, `run-step4b.sh`, `operator-s3p3.py`, `operator-s3p4.py`, the RUN-LOG files) are records, not replay code. Their local paths name the operator's machine; they are kept as produced.
- **Replays of the target determinations (note §3).** Run them on a copy of this folder: `work/audit-units/audit_units.py`, `followup1_checks.py` and `speeds_trace_frame.py` write their `*_out.json` into `work/audit-units/`, and the scripts of `work/calibration-F/code/` write their JSON files into `work/calibration-F/`. `work/audit-units/speeds_trace_frame.py` reads the release's `2-evidence/two-loop/gateA/A2-clifford-lab.py` through the operator's local path `$HOME/mnt/nLab materials/I8/2-evidence/two-loop/gateA/A2-clifford-lab.py`; put a copy of that public file there (or set `HOME` accordingly) before running it. Requirements for these replays: numpy, sympy and mpmath (tested with Python 3.10.12, sympy 1.14.0 and mpmath 1.3.0). Run the scripts of `work/calibration-F/code/` from that folder with `python3 -B`, not `-I`: they import `engine.py` from their own folder. `toy11_form.py` takes about 20–40 s and records its run time in `toy11_form.json`, so that one field differs from the released file; the others take seconds and reproduce their JSON byte for byte. `work/orientation-F/work/s_density.py` and `s_sorting.py` take a seed (the released outputs `*_seedN.out` are for seeds 1 and 8, and 3 and 14), and `s_tree.py` the seed 1.
- **L7 control.** `work/orientation/check_exchange.py`, the exact control named in `work/orientation/outbox/REPORT-exchange.md` (320 generator–colouring combinations; last line "All exact controls passed."), imports a helper from `work/orientation/check_orientation.py`. Both run from `work/orientation/` with `python3 -I -B`; `check_orientation.py` reads `work/audit-twisted/replay/d9/d9-mixed-result.json`, the first-prime detector of package v1.1 and the `rows_*.json` files listed above.
- Two steps of the target determinations have replays that read inputs of the π0 agent, which are not released (below): the physical reads (`work/physical-reads-G2/`, `work/physical-reads-F/`) and `work/link-term/check_ghost_background_l.py`. They cannot be rerun from this folder and are labelled *reported (π0-agent inputs withheld)* in the note.

## Exclusions

- Workspace areas with ongoing blind computations are not part of this release, and no file here reports their content. This includes `work/twisted/shared/TWISTED-STATUS-ADDENDUM-01.md`.
- STATE, lock and heartbeat files; operator `nohup` output; compiled kernels (`.so`, rebuilt by the package self-test). `work/char0/outbox/PREP-staging-2.sha256` therefore reports the kernels as missing; it also lists `inputs/certificates.zip`, which is the release's `order-three-code/certificates.zip`.
- From the release audit: finding 002 and the lines of the reports that describe ongoing blind work (`audit/WITHHELD.md`).

**Withheld link targets.** Some released files link to workspace files that are not released; the links are left as written and are dead here:
- `twisted/shared/TWISTED-STATUS-ADDENDUM-01.md` (linked from `TWISTED-STATUS-ADDENDUM-02.md`, which is sealed and published unchanged);
- files in `work/twisted/pi0/` (the π0 agent's stage reports, unit conventions, sign files and insertion map);
- files in `work/strategy/agent-A/` (agent A's responses and its π2 and π3 statements).

## Redactions

Files are published as produced. They contain local paths of the operator's machine and the human director's name; these were left unchanged, so that no seal is broken by an edit. No line of any file in `work/` or `archive/` was changed, and no device or account remark was removed. In particular `work/proof-over-Q/run-p1-p4/TRANSCRIPTS.sha256` verifies all 20 of its lines and `work/proof-over-Q/COMMIT-PROOF-S3.txt` verifies, and the hashes quoted in PROOF-S3 and in the note are those of the files here. The only seal lines that do not check here name files that are not in this folder: the p₂ unit files (packed in `work/s3-run-p2/results/units-67108837.tar.gz`; see Replay), the compiled kernels and `inputs/certificates.zip` in `work/char0/outbox/PREP-staging-2.sha256` (see Exclusions), and the runner's `OUT/` name in `work/s3-run/results/s3_result.sha256` (see Replay, Line endings).

## Notes on the sealed records

- **Registration of the read.** `work/twisted/shared/TWISTED-STATUS-ADDENDUM-02.md` §2 says that "the sign and shape hypothesis were registered". That statement is not borne out by `PREREGISTRATION-S3.md` and Addenda 01–04, which register proportionality for some of the 32 sign hypotheses but fix neither the shape signs nor the read; the shape signs and the read A₂ were fixed in Addendum 05, after the first-prime readout. The target registered before any result was −72 (preregistration), revised to +72 in Addendum 04.
- **Corrections to PROOF-S3** (the sealed document is not edited):
  - §3 row (c): the package self-test takes about 4 min at each prime (223 s elapsed at p₂; the printed times in `SELFTEST.txt` are cumulative), not 7–10 min.
  - §3 row (d): a work unit holds 0 to 480 canonical placements (144 on average; 3,072 of the 6,720 units are empty), so recomputing a unit takes about 1.3–1.7 min for a unit of average size, up to about 4–6 min for a full unit.

## Status

The results were produced by AI agents (OpenAI Codex/GPT and Anthropic Claude models) under human direction. The height bound, the exactness of the classical column and the exchange law were verified by an independent AI auditor agent; the final recovery was run in two independent implementations. An independent AI auditor agent audited the note and this folder before release, in three passes on 30 November, each with the verdict "ready after the listed fixes"; all findings are addressed in this version (`audit/`). Nothing has been reviewed by human experts.
