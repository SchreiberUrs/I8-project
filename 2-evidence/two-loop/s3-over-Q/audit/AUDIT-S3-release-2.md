# AUDIT-S3-release-2: second pass (delta audit of the revised note and package)

S3 auditor, second pass (AI agent, Claude), 30 November 2026, 09:48–10:40Z. Task: `inbox/FOLLOWUP-001.md`, on top of `work/release-s3/BRIEF-S3-audit.md`.
- I wrote only in `work/audit-s3-release/`. Nothing in `nLab materials/I8/` or `work/release-s3/` was changed.
- No blind area was opened. I opened the seven folders cleared in FOLLOWUP-001, and `work/classical-sign/` and `work/strategy/agent-B/stages/` by name only, to see whether two files exist.
- Labels: proved / checked / reported / forecast / heuristic / conditional / open.
- Each finding was written as its own file the moment I found it, and reported in chat.

## Verdict

**Ready after the listed fixes.** There is no blocking item.
- **The mathematics stands, and the fixes of the first pass are applied** (14 of 17 fully; 003, 006 and 007 with residues: FINDINGS-025, -026, -027).
- **The replay works.** I reran note §8 exactly as printed, including the new `replay-step4b.sh`, on my own fresh copy of the redacted mirror. Every data output is byte-identical to the recorded run (*checked*).
- **The PDF is clean.** It rebuilds from `src/` with 0 errors, 0 overfull boxes and 0 undefined references, and its text equals the delivered PDF's.
- **The new opening needs work.** It is mostly well done (jargon-free, labelled, the twist named once and correctly cited), but in several places it says more than the record, or less:
  - "what is left is a quantum one" (018);
  - a circular "consistent with" (020);
  - an undefined "full twisted computation" (021);
  - the unqualified 10¹⁵ forecast (022);
  - the literature claim (023);
  - the shape signs fixed after the first run (028).
- **Four abstract sentences are, on the record, stronger than the evidence:** "not yet a proof" (032), "never tested on the theory's quantum corrections" (023), "We found a brute-force algorithm that computes the required anomaly term … would take" (022), and "31 cancellation conditions" (031). The abstract is Urs's; each finding proposes a wording.

**Should fix:** FINDING-018, 020, 021, 022, 023, 025, 026, 032. **Minor:** FINDING-019, 024, 027, 028, 029, 030, 031.

## 1. First-pass findings: one-line verdicts

| # | Verdict |
|---|---|
| 001 | **Fixed.** §2.2 (0–480 canonical placements per unit, mean 144, 3,072 empty) and §6 row (d) are corrected; the s3-over-Q README lists it under "Corrections to PROOF-S3". |
| 002 | [line withheld: describes ongoing blind work] |
| 003 | **Fixed, with a residue (FINDING-025).** 132 files were added and `COMMIT-units*.txt` now verify. Every §3 pointer is to a planned file. But several §3 "checked" steps cannot be replayed from the release (π0's `insertion_map.py`; an unplanned `rows_000.json`; G1's scripts), and the π0 qualifier is a blanket paragraph. |
| 004 | **Fixed.** (a) The −72 → ±72 → −72 → withdrawn → +72 history in §3.2; (b) §2.3, and the abstract no longer says "registered read"; (c) §4 sentence and table; (d) §3.3 qualifiers. The ADDENDUM-02 sentence is in §4 and in the README. Residue on the bird's-eye level: FINDING-028. |
| 005 | **Fixed.** Items 1–5 and 7 use my texts (CPY's α is in the conditions). Item 6: no new fields, `proposal_status: "proposed"`. "In progress" was replaced via `new_excerpt`. The YAML parses; ids, dependencies, `E/` paths and statuses check. Nits: FINDING-029 items 3–5. |
| 006 | **Fixed.** On my redacted mirror, steps 1–3 pass as printed (11/11; 2 OK and "identical"; 4 hashes, 6/6 + 6/6, 6720 + 6720, run info). TRANSCRIPTS.sha256 gives 16/20. The REDACTED-HASHES spec checks: 34 rows, every original SHA-256 right, covering seals complete. Residue: FINDING-027 item 1. |
| 007 | **Partly fixed (FINDING-026).** Items 1, 3 and 4 are done as decided. Item 2 is not: one rewrite stays absolute; unredacted twins and archive copies remain; the README sentence is untrue. |
| 008 | **Fixed** (§6 row (c), README). |
| 009 | **Fixed.** 169 `\ev`, 0 unresolved, none relative to `work/`; §8 uses `\fn` and says so. |
| 010 | **Fixed.** All 137 labels start with a vocabulary word (checked 44, reported 36, proved 20, conditional 17, open 12, forecast 5, heuristic 3). §1.4 gained its two sentences; §7.3 now says "reported"; §7.1's `[open]` was moved. |
| 011 | **Fixed.** Every command goes through `one`, with the reason; `W`, `R1–R4`, `F1–F4` and `O` are explicit; `replay-step4b.sh` exists and works. All tested by me (§3 below). Small points: FINDING-027. |
| 012 | **Fixed** (§6 T1 item 7, T2; claim open-S3-T1). |
| 013 | **Fixed** (§2.3). |
| 014 | **Fixed** (§6 T4). |
| 015 | **Fixed.** `pdftitle` equals the printed title (pdfinfo); the date line reads "30 November 2026"; the README row reads "Note, 30 November 2026". |
| 016 | **Fixed** (footnote to the §4 table; it matches `readout.py` l. 63 and my replay's "32 of 32"). |
| 017 | **Fixed** (§3.1, §7.2, claim T2-S3-target, labelled *reported* with the source). |
| Nit "below 5,792" | **Fixed** ("at most 5,792", §4). |
| Nit π2 | **Fixed** (§7.2, matches TWISTED-STATUS). |
| Nit README T3 | **Fixed** (top-level README bullet). |
| ALERT-002 / FOLLOWUP-003 | **Applied.** The abstract equals v4 word for word (my script, with only the allowed merged parenthesis), as one paragraph, `%nolabel`. On the body's alignment with it, see FINDINGS-020, -021, -032. |

## 2. New findings (one file each in `outbox/`)

| # | Severity | Location | One line |
|---|---|---|---|
| 018 | should fix | §1.1 ¶2 | "what is left is a quantum one": the two-loop question is local and perturbative, needs β matched to the Planck scale, and excludes light states, nonlocal terms and global effects |
| 019 | minor | §1.1 ¶1–2 | O2-existence is *verified*, not "audited"; "with or without an action" needs O3-theorem-II |
| 020 | should fix | §1.1 ¶5, §7.2 | "Granting all four, … consistent with the twisted model computing the physical terms" grants π3 itself: circular |
| 021 | should fix (abstract: Urs) | §1.1 ¶6, §7.3, abstract | "the full twisted computation" is undefined; the cited §9.5 describes S3 itself; no forecast or plan file backs "within computational reach" |
| 022 | should fix (abstract: Urs) | abstract, §1.1 ¶3, §1.2 | 10¹⁵: single-agent unaudited forecasts, not lower bounds, for a measurement whose classical dual and one-loop subtraction are unbuilt; a projection, not "the anomaly term"; the budget is "assumed" |
| 023 | should fix (abstract: Urs) | abstract, §1.1 ¶4 | Literature check unrecorded; loop-level twisted-M-theory checks exist (Costello 1705.02500, Oh–Zhou 2002.07343); Costello–Li 1606.00365 not cited |
| 024 | minor | §4 l. 2 | "a day and a half" per prime: p₁ took 69.5 h |
| 025 | should fix | §3 | §3 steps that cannot be replayed from the release (π0 inputs; `rows_000.json`; G1's scripts; local-mount path) still carry *checked* |
| 026 | should fix | REDACTIONS, s3-over-Q README | Path redaction incoherent: one absolute rewrite, unredacted twins and archive copies, untrue README sentence, CRLF→LF in the test tool |
| 027 | minor | §8, README, `replay-step4b.sh` | 16/20 is conditional on a pending candidate; step 3x writes into the evidence folder; guard scope; 4b timing; step 6 has no "Expected" |
| 028 | minor (abstract: Urs) | §1.1 ¶5, abstract | Only "the value" is said to be post hoc; the five shape signs were also fixed after p₁ (one of 16) |
| 029 | minor | drafts, claims, §7.4, §9 | README-for-agents points to PROOF-S3 §5; "made relative"; claims nits; "I8 project" vs "I₈ Project"; self-references to this audit |
| 030 | minor | §3.2 | Undefined "H²": opposite direction to the cited AUDIT-units ("c ∝ H²"), and the record's −1/64 is written +1/64 |
| 031 | minor (abstract: Urs) | abstract | "31 cancellation conditions" against "32 linear conditions, 31 proportionality" |
| 032 | should fix (abstract: Urs) | abstract | "not yet a proof of cancellation" against §9.5, "no path to establishing cancellation in this formulation" |

## 3. Replay of note §8 exactly as printed (checked)

- **Mirror.** `replay-2/2-evidence/two-loop/s3-over-Q/` holds the 508 planned files, copied and verified (all 508 SHA-256 and sizes equal to the plan; none missing). On it:
  - I applied the 85 §2a rewrites line by line (16 files; every "old" text matched). Each resulting hash equals the writer's test copy, except three CRLF files (FINDING-026 item 5).
  - I added `replay-step4b.sh` from `drafts/` (ee3a9f87…).
  - `replay-2/2-evidence/order-three-code/certificates.zip` is a symlink to the public file, so that `$W/../../../order-three-code/certificates.zip` resolves as printed.
- **Run.** The commands were extracted verbatim from `sec-replay.tex` (`tools2/printed-blocks.sh`) and run unchanged by `tools2/run-printed.sh`, with python-flint 0.9.0 on `PYTHONPATH`, Python 3.10.12 and numpy 2.2.6. A first attempt in the background was stopped by the environment during step 4b and is kept as `replay-2-out/run1-killed/`. The complete run is `replay-2-out/run2/` (10:08:56–10:11:04Z).
- **Mirror untouched.** The mirror's file hashes before and after the run are identical.

| Step | Exit | Result | Compared with the recorded run |
|---|---|---|---|
| 1 | 0 | 11 lines OK | STEP-1 identical file (062557a5…) |
| 2 | 0 | 2 OK, "L1 certificate: identical" | identical file (7101862c…) |
| 3 | 0 | hashes 9beaf6b8…, 51f11d90…, 87db1555…, ea30962e…; 6/6 + 6/6; 6720/6720 + 6720/6720; 177.7 and 176.9 CPU-h; run info | identical up to path prefixes |
| 3x | 2 | p₁ manifest 18/18 OK; p₂: archive not yet made (as the note says) | — |
| 4 | 0 | exactly one hypothesis; c = 22413303, 26869742 | OUT-2.json ee73d3aa…, OUT-3.json 833c7fbf…: **byte-identical**; transcript = the original's minus its echo and failed-p₄ lines |
| 4b | 0 | rank 230, dimension 32, all arrays equal, c = 20840421 equal to F4 (make_detector 97 s) | OUT-4.json 5c433d23…, detector 5b92be11…: **byte-identical**; transcript identical except time and paths |
| 5 | 0 | `VERDICT: lifted; c = 9/512; all 31 conditions hold over Q` | SUMMARY-p1-p4.json 32ada281…: **byte-identical**; transcript identical up to path prefixes |
| 6 | 0 | — | RECOVERED-p1-p4.json f1aa6ca2…: **byte-identical** |
| 7 | 0 | 262 262 / True | identical file (35411b2d…) |
| 8 | 0 | 39 of 39; 20 of 20 | identical file (492b85d3…) |

My transcript hashes (first 16 hex digits):
- STEP-1 062557a52addf701; STEP-2 7101862c9070d6b2; STEP-3 4b8358fe12205c3f; STEP-3x f8d31279d18f448b;
- STEP-4 be9064a011af4aae; STEP-4b (wrapper) 56865fd4cf1a525d; step4b/STEP-4b.txt 21fbf9c24794e953;
- STEP-5 a7cc3ea51de2631a; STEP-6 e3b0c44298fc1c14 (empty); STEP-7 35411b2da017be44; STEP-8 492b85d3c40d6348.

## 4. The 132 added files and the seals

- [line withheld: describes ongoing blind work]
  - [line withheld: describes ongoing blind work]
  - [line withheld: describes ongoing blind work]
  - [line withheld: describes ongoing blind work]
  - [line withheld: describes ongoing blind work]
  - the other keywords give 0 hits.
  
  [line withheld: describes ongoing blind work]
- **Every pointer in §3** is to a planned file *(checked, check_ev)*. Replayability of the §3 steps: FINDING-025.
- **Seals.** I ran all 76 planned seal files on the redacted mirror (`tools2/seal_check2.py`, each from the base directory that resolves its names), 7,025 lines in all. With the right bases there are 284 OK, as the writer reports. Every failure has the writer's explanation:
  - 6,720 p₂ units (archive not made);
  - 11 `.so` files and `certificates.zip` in PREP-staging-2;
  - 8 redacted files: TRANSCRIPTS 4, golden logs 3, RUN-PLAN-primes 1;
  - `s3_result.sha256` names `OUT/`; its hash equals R1.
  
  The writer's list does not say that `placement-check/frozen/SHA256SUMS` resolves from `package-v1.1/` and the three `calibration_*.sha256` from `staging/package-v1.1/`; both pass there.

## 5. Other checks

- **Arithmetic and record.**
  - 72 = 2¹²·9/512, and 72·v² = 9/512 (also by rerunning `audit_units.py` and `followup1_checks.py`);
  - the CRT identities and the residues are as in pass 1;
  - p₁'s wall time is 4172 min (FINDING-024);
  - the dates of the registration history agree with the files (pass 1, unchanged);
  - REPORT-classical-sign is dated 26 Nov, so "all after the first readout" in §3.3 is right;
  - REPORT-phase-F was sealed at 17:13Z, unchanged from the controller's snapshot (5118091c…).
- **Literature.** I checked on their arXiv pages: RSW 2111.03049 (title, authors; Conjecture 0.1 and "holomorphic-topological" in the PDF), Costello 1610.04144, Costello–Li 1606.00365, Costello 1705.02500 and Oh–Zhou 2002.07343 (FINDING-023).
- **Two-loop paper.** I read §1, §7.10 ("cost of each reading"), §9.2–9.7 and the abstract, for 018, 021, 022 and 032.
- **Claims.** Checked against the public CLAIMS.yaml: schema, vocabulary, dependencies, `E/` paths and amendment targets; all pass.
- **Drafts.** The four DIFFS reproduce exactly against the public files. All 23 source hashes and sizes of RELEASE-ITEMS rows 1–23 match.
- **Names.** "Urs", "Schreiber" and "us13" occur 0 times in the note sources, the PDF text, the claims file, the s3-over-Q README, `replay-step4b.sh` and the added diff lines.
- **PDF.** Rebuilt in a fresh folder: 18 pages, 0 errors, 0 overfull boxes (23 underfull), 0 undefined references or citations. The `pdftotext` output is identical to the delivered PDF's (c3ef7bc9…, which RELEASE-ITEMS also lists). Theorem 5.1 and Corollary 5.2 match the claims file.

## 6. What I did not check

- **Trust base.** T1–T3 themselves, the unit archives, and the proofs of L1, L6 and L7 (as in pass 1).
- **The physics of the target.** I did not re-derive the target's physics: unit, frame and sign chains beyond rerunning the replay scripts that run from the release (FINDING-025) and reading the reports.
- **Scripts not run.** `physical-reads-*`, `link-term/check_ghost_background_l.py` and `orientation/check_calibration.py` cannot run from the release. `orientation-F/work/s_tree.py` needs a seed argument, which I did not supply. Of the calibration-F scripts I ran only `anchors.py` and `phase_checks.py`; the `toy*` scripts I did not run.
- **The 123 manual redaction candidates.** Not decided by me (D10). I checked only their effect on the seals and transcripts.
- **Things that do not yet exist:** the p₂ unit archive, the released REDACTED-HASHES.tsv, and the controller's final merge of the claims file.
- **The twisted note** (group F, optional), and the two-loop paper beyond the sections named above.
- **The controller's blind re-scan.** I cannot see the blind areas' contents.

## Housekeeping

Created in `work/audit-s3-release/`:
- `outbox/FINDING-018…032.md` and this report;
- `STATE.json`;
- `tools2/` (abstract_cmp.py, parse_redactions.py, redactions_parsed.json, copy_mirror2.py, apply_2a.py, printed-blocks.sh, run-printed.sh, seal_check2.py, path_scan.py, blind_scan.py);
- `replay-2/` (the mirror, 34.4 MB; `REDACTED-2a.tsv`; the certificates.zip symlink to the public file);
- `replay-2-out/` (run2, run1-killed, mirror hashes before and after, seal-check, blind-scan).

Outside the shared folder (VM home): python-flint in `~/flintlib`. The scratch copies `~/scratch2` and `~/build-s3` have been removed.
