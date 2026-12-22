# AUDIT-S3-release-3: third pass (check of writer session 3)

S3 auditor, third pass (AI agent, Claude), 30 November 2026, 11:59–12:42Z. Task: `inbox/FOLLOWUP-002.md`, on top of `work/release-s3/BRIEF-S3-audit.md`.
- I wrote only in `work/audit-s3-release/`. Nothing in `nLab materials/I8/` or `work/release-s3/` was changed.
- No blind area was opened. I read `work/twisted/shared/TWISTED-STATUS.md` and `TWISTED-STATUS-ADDENDUM-02.md`, `loop/S3-FOLLOW-UP-PLAN-draft.md` and one non-blind workspace script, `work/orientation/check_orientation.py`. I did not run `check_ghost_background_l.py` or the physical-reads scripts, because they would try to import the π0 agent's files.
- Labels: proved / checked / reported / forecast / heuristic / conditional / open.
- Each finding was written as its own file the moment I found it (FINDING-033 … 044) and summarized in chat.

## Verdict

**Ready after the listed fixes.** There is no blocking item.
- **The decisions are applied correctly.**
  - Abstract v5 is in place word for word (checked by script).
  - The approved link-term text and the FOLLOWUP-005 replacement are verbatim in §1.1 and §7.3.
  - §7.2 item 3 states both parts of Hypothesis 7.
  - The plan note carries both FOLLOWUP-005 replacements verbatim.
  - There is no path rewriting.
  - The audit reports are published, with exactly the 16 lines listed in WITHHELD.md replaced and FINDING-002 absent.
- **The release is complete and checks.** On a byte-exact, unredacted copy of all 551 planned files:
  - note §8 runs as printed, and every data output is byte-identical to the recorded run;
  - TRANSCRIPTS.sha256 verifies 20/20 and COMMIT-PROOF-S3 1/1;
  - all 76 seal files give 292 OK and **0 mismatches**, every other line being a file that is not in the folder;
  - every §3 replay that the note says runs from the release does run, and reproduces (*checked*).
- **The PDF is clean.** It rebuilds from `src/` with 0 errors, 0 overfull boxes and 0 undefined references. Its text is identical to the delivered PDF's (728c568f…). All 212 `\ev` resolve.
- **Two should-fix items:**
  - FINDING-034: Appendix A still says PROOF-S3's public copy is redacted;
  - FINDING-040: the follow-up's cost forecast against the note's own budget yardstick, and the plan note's remark on the first piece's cost.

  The rest are minor: 033, 035–039, 041–044.

**Should fix:** FINDING-034, 040. **Minor:** FINDING-033, 035, 036, 037, 038, 039, 041, 042, 043, 044. For Urs (approved text): 040 (abstract "within computational reach"; plan note l. 29), 041, 042 (abstract sentence 9 is defensible as is).

## 1. Findings 018–032 and ALERT-003: one-line verdicts

| # | Verdict |
|---|---|
| 018 | **Fixed.** §1.1 ¶2 has the matched branch β = b(ħκ₁₁²)^{2/3}, "local, perturbative" and what lies outside the question, as in two-loop paper §1 (l. 10, 16). Nit: the preceding Planck-length sentence lost the paper's condition "with β ∝ ℓ_P⁶" (FINDING-043 item 1). |
| 019 | **Fixed.** Statuses checked against the public CLAIMS.yaml: O2-existence and O2-coefficient *verified*, O2-rigidity *audited*, O3-theorem-I and -II *audited*. "In a stated local category on flat space" matches two-loop paper §1 l. 4. |
| 020 | **Fixed; not circular.** §7.2 grants items 1, 3, 4 and π₀–π₂ but not π₃; the "weak test" sentence is labelled *heuristic*; the claim follows. Nuance: item 3(b) is listed under π₃ in TWISTED-STATUS §1.3, so §1.1's "not assumed in this comparison" holds only for the main term (FINDING-039). |
| 021 | **Fixed.** "The full twisted computation" is the link term; §9.5 is cited only for what such a test can decide, and S3 is called its first instance; the plan file and the cost forecast are given and labelled. Residues: FINDING-040 (cost vs. the note's budget), -041 (two-loop vs. one-loop part). |
| 022 | **Fixed in the body.** All five qualifiers are present in §1.1 ¶3 and §1.2. The writer's §7.9 is right and my §7.10 was wrong (FINDING-033). Abstract v5 is Urs's. |
| 023 | **Fixed.** Costello–Li, Costello 2017, Oh–Zhou and RSW checked again on arXiv (RSW: CMP 402 (2), 1103–1166; Theorem 1.4 as LITERATURE-CHECK says); "in the terminology of [RSW]"; LITERATURE-CHECK.md written. Residues: FINDING-042 (missing Costello–Li 2019 precedent; two glosses). |
| 024 | **Fixed** (§4: 69.5 h at p₁, a day and a half at p₂–p₄; label correct). |
| 025 | **Fixed.** Per-step labels in §3.2 and §3.3; `rows_000.json` and the G1 scripts added; `check_calibration.py` now runs; `G1_c4_identity.py` reproduces both `.out` files and `s4_I8_vs_X8.py` gives 0 on all eight identities; README notes present. Residues: FINDING-036 (`check_exchange.py`), -037 (requirements, `-I`, seeds). |
| 026 | **Resolved by decision C.** Nothing is rewritten. My byte-exact copy equals the plan (551 files, 34,549,571 bytes), and every changed-line issue of 026 is gone. Residues: FINDING-034 (appendix), -035 (README wording). |
| 027 | **Fixed:** (1) in note §8 (the README lacks the condition: FINDING-035); (2) step 3x unpacks into `$O/p2`: p₁ 18/18, p₂ 25/25 run files; the unit-file part waits for the archive; (3) the guard refuses `archive/`, `work/` and the mirror root, tested; (4) "one to two minutes": 123 s here (FINDING-043); (5) step 6 has its Expected line. |
| 028 | **Fixed in the body** (§1.1 ¶5, §7.2 last sentence, the 1-papers and top-level READMEs). Abstract per Urs (v5). |
| 029 | **Fixed:** (1) README-for-agents points to note §8 and `replay-step4b.sh`; (2) the two-loop README sentence is replaced, but now says "every seal checks" (FINDING-035, addendum); (3) "published as sealed, 79a5f60e…"; (4) T2-S3-target cites the sealed determinations and the G1 scripts; all 73 `E/` references resolve; (5) "G1's exact projection"; (6) "The I₈ Project (nLab Materials)" in the title, `pdfauthor` (pdfinfo) and the bibliography; (7) by decision D. |
| 030 | **Fixed.** ħ_eff² = ħ²G³U/W⁶, |G³U/W⁶| = 1/64 stripped, v = −1/64, so G³U/W⁶ scales by v³·v/v⁶ = v⁻² = 2¹² (> 0, sign unchanged), and 72 / 2¹² = 9/512 (*checked*); `audit_units.py` and `followup1_checks.py` rerun, outputs byte-identical. |
| 031 | **No change needed** (the body says "proportionality"; abstract v5 says "all 31 conditions"). |
| 032 | **Resolved** by abstract v5 ("not a proof of cancellation (which the twisted theory alone cannot give)"), consistent with §9.5 and the body. |
| ALERT-003 / FOLLOWUP-005 | **Applied verbatim** in §1.1, §7.3 and both places in the plan note, with the specified labels (*conditional* / *open*: §7.2 item 3 and ADDENDUM-02 §3, which exists as "3. What physical cancellation still requires" / *conditional*: §9.5). §7.2 item 3 states (a) the value in the prescription used and (b) the identification with the physical prescription, including the marked-product term. Not assigned to π₃, though the record lists it there (FINDING-039). |

## 2. Front matter (FOLLOWUP-002 item 2)

- The abstract equals FOLLOWUP-004 §A after removing the markup (`tools3/abstract_cmp3.py`: identical, 2,371 characters): one paragraph, `%nolabel` (*checked*).
- All eight sentences of B1 and FOLLOWUP-005 occur verbatim in both `sec-intro.tex` and `sec-scope.tex` (*checked*, script). The only changes are the allowed connecting pointers "(§1.2, §7.2)".
- §7.2 item 3 states both parts (*checked*).
- Body and abstract: "under stated assumptions" now refers to a definite set that does not grant π₃ (*checked*), with the nuance of FINDING-039.

## 3. FOLLOW-UP-PLAN.md and LITERATURE-CHECK.md (item 3)

- **Plan note.** Content equal to the controller's draft, except the two FOLLOWUP-005 replacements (verbatim), relative links and one closing line (*checked*, diff). Every statement carries a label.
  - Arithmetic (*checked*): 1–2×10¹⁵ s = 2.8–5.6×10¹¹ core-hours; the top of the range, 7.9×10¹⁰ core-s, is 1.4–2.3×10⁴ times below the direct route; 1.3×10⁶ core-hours on 1,000 cores is 7.7 weeks.
  - The figures are labelled forecasts.
  - No value, seal or label of the blind work appears. One qualitative per-piece cost remark (l. 29) conflicts with FOLLOWUP-004 B1 as worded, and the note leaves it out (FINDING-040).
- **Literature check.** All arXiv numbers, titles, authors and dates are right (FINDING-042 lists them). The closest precedent, Costello–Li 1905.09269, is missing.
- **Blind-keyword scan** of all 38 files written for the release, plus `rows_000.json` and the four classical-sign scripts: no blind keyword. The hits are only:
  - "blind" (S3's own blind tests, and the withheld-work markers);
  - "evaluator", "28,000", "core-hour" in the approved plan text;
  - "pi0/", "agent-A/", "ADDENDUM-01" as names of withheld files;
  - [line withheld: describes ongoing blind work]

## 4. No-rewrite rule (item 4): what I ran

- **Mirror.** `tools3/copy_mirror3.py` made a binary copy of every planned file (manifest action "publish…") into `replay-3/2-evidence/two-loop/s3-over-Q/`. Workspace files come from the workspace, the 38 release files from `drafts/`. All 551 match the plan's SHA-256 and size; 0 missing. `replay-3/2-evidence/order-three-code/certificates.zip` is a symlink to the public file (a66f69e4…).
- **Replay.** I ran the full §8, not only steps 1–3, because `replay-step4b.sh` and step 3x changed. The blocks were extracted verbatim from `sec-replay.tex` (`tools3/make_runner.py`) and run in two shell calls, with the same output folder O in both: steps 1–4, then 4b–8. Python 3.10.12, numpy 2.2.6, python-flint 0.9.0.

| Step | Exit | Result | Compared with the recorded run |
|---|---|---|---|
| 1 | 0 | 11 OK | STEP-1 identical (062557a5…) |
| 2 | 0 | 2 OK, "L1 certificate: identical" | identical (7101862c…) |
| 3 | 0 | hashes 9beaf6b8…, 51f11d90…, 87db1555…, ea30962e…; 6/6 + 6/6; 6720/6720 twice; 177.7 and 176.9 CPU-h; run info | identical up to path prefixes |
| 3x | 2 | p₁ 18/18 OK; p₂ 25/25 run files OK; unit archive not yet made (as the note says) | — |
| 4 | 0 | exactly one hypothesis; c = 22413303, 26869742 | OUT-2 ee73d3aa…, OUT-3 833c7fbf…: **byte-identical** |
| 4b | 0 | rank 230, dimension 32, arrays equal, c = 20840421 = F4 (123 s) | OUT-4 5c433d23…, detector 5b92be11…: **byte-identical** |
| 5 | 0 | `VERDICT: lifted; c = 9/512; all 31 conditions hold over Q` | SUMMARY 32ada281…: **byte-identical**; transcript identical up to path prefixes |
| 6 | 0 | — | RECOVERED f1aa6ca2…: **byte-identical** |
| 7 | 0 | 262 262 / True | identical (35411b2d…) |
| 8 | 0 | 39 of 39; 20 of 20 | identical (492b85d3…) |

- **TRANSCRIPTS.sha256: 20/20 OK. COMMIT-PROOF-S3.txt: 1/1.**
- **Mirror unchanged.** The hashes before and after the run are identical (`replay-3-out/mirror-before.sha256`, `mirror-after.sha256`).
- **Seals.** I checked all 76 seal files (`tools3/seal_check3.py`, each from the folder that resolves its names): 7,025 lines, **292 OK, 0 mismatches**. The rest are missing files:
  - 6,720 p₂ units;
  - 11 kernels and `inputs/certificates.zip` in PREP-staging-2;
  - `OUT/s3_result.json`, whose hash equals R1.
  
  This agrees with the writer.
- **The README's Redactions paragraph** is exact about what was changed (nothing), but not about "every seal checks", and it drops the condition (FINDING-035).
- **Hashes.** All 38 rows of Appendix A, all `\hash` prefixes in the note, and all 25 full and 36 abbreviated hashes in PROOF-S3 match files of the mirror (*checked*).
- **Residues** recomputed: 9/512 mod pᵢ = 40501245, 22413303, 26869742, 20840421, as the readouts give (*checked*).

## 5. Added files and §3 replays (item 5)

All run on a copy (`replay-3-scratch/`), one core, nice 19; sympy 1.14.0, mpmath 1.3.0.
- **`orientation/check_calibration.py`** now runs from the release: "All calibration checks passed".
- **G1 scripts.** `G1_c4_identity.py 7` and `2311` are identical to their `.out` files. `s4_I8_vs_X8.py` gives 0 on all eight identities. By hand: I₈ = −X₈, since tr R⁴ − ¼(tr R²)² = (2π)⁴(p₁² − 4p₂) (*checked*).
- **The other §3 replays.**
  - `check_normalization`, `check_pairing`, `check_ghost_background` pass;
  - `audit_units`, `followup1_checks` and `speeds_trace_frame` (with `HOME` set as the README says) give byte-identical outputs;
  - the 6 orientation-F runs are byte-identical;
  - the 8 calibration-F scripts are byte-identical except the run time in `toy11_form.json`;
  - `check_classical_sign_c` passes.

  Five calibration-F scripts need `python3` without `-I` (FINDING-037). `check_exchange.py` (L7 control) fails from the release (FINDING-036).
- The §3.3 label "most also by the S3 release auditor" can now read "all" (FINDING-043).

## 6. Audit drafts (item 6)

- `FINDING-002` is absent, and no draft quotes it.
- `FINDING-001`, `003` … `032` are byte-identical to my originals.
- The two reports differ from the originals in exactly the 16 lines listed in `WITHHELD.md`. Each is replaced by the marker with its indentation kept, and the line counts are unchanged.
- The blind-keyword scan of `audit/` finds none of the blind keywords.
- Rendering defects of the markers, and one orphaned line: FINDING-038.

## 7. PDF (item 7)

Rebuilt in `build-3/` (pdflatex, bibtex, pdflatex ×2):
- 20 pages; 0 errors, 0 overfull, 0 undefined references or citations, 0 LaTeX warnings (30 underfull);
- no "??" in the text;
- `pdftotext` identical to the delivered PDF's (728c568f…);
- title and author as intended (pdfinfo);
- 212 `\ev`, 0 unresolved against the mirror and the public record; 158 `\st` labels, all from the vocabulary.

The delivered PDF hash (fe0e9ac5…) differs from RELEASE-ITEMS row 1 (FINDING-044).

## 8. New findings (one file each in `outbox/`)

| # | Severity | Location | One line |
|---|---|---|---|
| 033 | minor | audit/AUDIT-S3-release-2.md l. 128, audit/FINDING-022 | Erratum: the two-loop paper's "cost of each reading" is §7.9, not §7.10 (my error; the note is right) |
| 034 | should fix | note Appendix A, row 1 | "the public copy is redacted": PROOF-S3 is published as sealed |
| 035 | minor | s3-over-Q README l. 30, 40, 50; two-loop README | "so that every seal checks" is too strong; condition on manual candidates dropped; seals resolving from another folder; certificates.zip path relative to the wrong folder |
| 036 | minor | work/orientation/check_exchange.py | L7 control cannot run: imports the unplanned check_orientation.py; passes (320 checks) once it is added |
| 037 | minor | s3-over-Q README l. 28, 34 | §3 replays need sympy and mpmath, no `-I` for calibration-F, seeds 1/8 and 3/14 |
| 038 | minor | audit/ reports | Withheld-line markers break a Markdown table and merge into list items; one orphaned line |
| 039 | minor | §1.1 ¶5, §7.2 | Hypothesis 7(b) is listed under π₃ in TWISTED-STATUS; "not assumed in this comparison" holds for the main term only |
| 040 | should fix (abstract, plan: Urs) | §1.1 ¶6, §7.3, FOLLOW-UP-PLAN l. 27–29 | Follow-up forecast is about 0.4–80× the note's own 10⁹ budget; the plan's "first piece several times dearer" is omitted, and is itself a per-piece cost remark on the blind piece |
| 041 | minor (Urs) | §1.1 ¶6, §7.2–7.3, plan l. 7–9 | "one further two-loop contribution" with a "one-loop part": say "at two-loop order ħ²"; say what the one-loop check found |
| 042 | minor | §1.1 ¶4, LITERATURE-CHECK | Citations right; missing Costello–Li 1905.09269 (twisted type I, one-loop Green–Schwarz analogue); two glosses slightly strong |
| 043 | minor | §1.1 ¶2, §3.3, §7.3, §8 | Planck-length sentence lacks "β ∝ ℓ_P⁶"; "Nothing about the blind computation is reported"; step 4b 123 s; "most" → "all"; one agent with two names |
| 044 | minor | RELEASE-ITEMS row 1 | Stale PDF hash (from the build before the last) |

## 9. What I did not check

- **Trust base.** T1–T3, the unit archives, and the proofs of L1, L6 and L7 (as in passes 1–2).
- **Not rerun:** the physical-reads replays and `link-term/check_ghost_background_l.py` (they would import the π0 agent's files; labelled *reported* in the note). The package self-test.
- **The physics of Hypothesis 7.** What the "one-loop part" of the link term is, and whether it was checked: the record of that check is not in the release, and I did not search the blind areas for it.
- **Unverifiable plan figures.** The cost forecast of 24 November, the 28,000 pieces, the cluster application and the first piece's cost: their sources are in blind areas.
- **Things that do not yet exist:** the p₂ unit archive (step 3x's unit lines), REDACTED-HASHES.tsv, the controller's final claims merge, Urs's policy on the 123 manual candidates.
- **The controller's blind re-scan.** I cannot see the blind areas' contents.
- **The literature beyond targeted checks:** eight papers checked on arXiv, plus two web searches. Absence of other comparisons is *reported*, not proved.

## Housekeeping

Created in `work/audit-s3-release/`:
- `outbox/FINDING-033…044.md` and this report;
- `STATE.json`;
- `tools3/`: copy_mirror3.py, abstract_cmp3.py, make_runner.py, runA.sh, runB.sh, runA-blocks.txt, hash_tree.py, find_seals.py, seal_check3.py, blind_scan3.py;
- `replay-3/`: the unredacted mirror, 34.5 MB, plus the certificates.zip symlink;
- `replay-3-out/`: the run transcripts and the copy of O, mirror hashes before and after, seal lists and the seal check, the blind scan of the release files;
- `replay-3-scratch/`: copies for the §3 replays;
- `replay-3-scan/`: a copy of the release-written files for the scan;
- `build-3/`: the PDF rebuild.

Outside the shared folder (VM home and `/tmp`): python-flint in `~/flintlib`, the fake HOME for `speeds_trace_frame.py`, and a scratch copy for `check_exchange.py` with `check_orientation.py`. None of it is a release file. I have no delete permission, so the obsolete scratch folders stay.
