# AUDIT-S3-release: independent release audit of the S3 note and its evidence package

S3 auditor (AI agent, Claude), 30 November 2026, 07:11–08:00Z. Written only in `work/audit-s3-release/`. Nothing in `nLab materials/I8/` or `work/release-s3/` was changed; no blind area was opened. Labels: proved / checked / reported / forecast / heuristic / conditional / open.

## Verdict

**Ready after the listed fixes.**
- [line withheld: describes ongoing blind work]
- **Should fix** before release: FINDING-001, 003, 004, 005, 006, 007, 011.
- **Minor:** FINDING-008, 009, 010, 012, 013, 014, 015, 016, 017.

The mathematical content stands. I reproduced the final run from the planned evidence alone, byte for byte, and confirmed the theorem with a third implementation of my own *(checked)*. The trust base T1–T3 is stated correctly, and so are the scope and the conditions of the physical reading. The note has no overclaim about M-theory. The registration history is mostly right. It is incomplete or suggestive in four places (FINDING-004), and the same imprecision appears in the claims (FINDING-005).

## Findings (each is a file in `outbox/`)

| # | Severity | Location | One line |
|---|---|---|---|
| 001 | should fix | note §2.2, §6(d); PROOF-S3 §3(d) | Work units do not have 144 placements: the count is 0–480 (mean 144), and 3,072 units are empty |
| 002 | [line withheld: describes ongoing blind work] | | |
| 003 | should fix | note §3; plan groups E-orientation / E-units | The target's sign and magnitude rest only on controller summaries; the sealed reports are not planned, and `COMMIT-units*.txt` fail |
| 004 | should fix | note abstract, §2.3, §3.2–3.3, §4 | Registration: the target was −72 first; A₂ and all-plus signs were registered after p₁; p₂ was predicted after its run started; "two blind determinations" were not blind to the S3 value |
| 005 | should fix | CLAIMS-additions-S3.yaml | `T2-S3-collections` "verified" is too strong; two amendments say a necessary condition "passes/holds" before naming its conditions (and omit CPY); predictions entry; schema |
| 006 | should fix | REDACTIONS; note §8; s3-over-Q README | Redactions break seal checks that the replay expects: steps 1 and 3 and TRANSCRIPTS 20/20 |
| 007 | should fix | REDACTIONS | Missed paths (`$HOME/mnt/nLab materials/…`, `nLab materials/I8/`); 15 rewrites stay absolute; the name policy is not uniform |
| 008 | minor | note §6(c) | Self-test "2–223 s" are cumulative times: about 4 min, not 7–10 min |
| 009 | minor | note §8 | Seven `\ev` paths are relative to `work/`, against the stated convention |
| 010 | minor | note labels | "audited" and "derived" fall outside the vocabulary; "forecast" and "open" are misused in places |
| 011 | should fix | note §8 | Commands printed without `one`: steps 2 and 6 fail (guard asserts nice 19, one CPU); run-step4b.sh is not runnable in the mirror and would overwrite transcripts |
| 012 | minor | note §6 T1(7), T2 | Two of placement-check's five units are empty |
| 013 | minor | note §2.3 | S0b checked 32 of 262 tests (released status derived) |
| 014 | minor | note §6 T4 | The "eight steps 01:43:24–34Z" leave out step 4's exit 1 and step 4b |
| 015 | minor | main.tex | `pdftitle` differs from the printed title; the "draft" date line |
| 016 | minor | note §4 | "32 of 32" (the package counts the pivot row) against "31 conditions": not explained |
| 017 | minor | note §3.1, §7.2 | CPY's 1/384 holds in CPY's convention 2κ₁₁² = (2π)⁵ℓ₁₁⁹; the convention is not stated |

## What I verified

### 1. Arithmetic recomputed independently (`tools/arith.py`; checked)

| Quantity | Note / sources | Mine |
|---|---|---|
| 9·512⁻¹ mod p₁..p₄ | 40501245, 22413303, 26869742, 20840421 | same; the four pᵢ are prime and distinct |
| b³ = −c mod p₂, p₃, p₄ | 44695534, 40239077, 46268356 (readouts) | same |
| CRT, 2 primes | 512x − 9 = 273·M₂ | 273 · M₂; x = 2401332250017864 |
| CRT, 3 primes | (brief: 267·M) | 267 · M₃; x = 157608800526953084482464. The note does not use it |
| CRT, 4 primes | 512x − 9 = 403·M₄, x = 15964435732822895676053639813383 | same |
| √(p₁/2), √(p₁p₂/2) | 5,792; 47,453,121 | ⌊·⌋ = 5792; 47453121 (the note's "below 5,792" should read "at most") |
| M₄; bits | 20282360037730328997864673906829; 104 | same; 104 bits |
| 2B < M₄; bits of B, 2B | 102, 103 | 102, 103; M₄ − 2B = 10715925935142319727558559925841 (matches ADDENDUM-04 and VERIFY-four-primes) |
| p ∤ d | claimed | d = 2¹⁷·3⁴·5⁴·7³·11·13·17·19·23, so no pᵢ divides d |
| D_X/d; old certificate | needs five primes | D_X/d = 6435; 2·B_old has 127 bits > M₄ |
| max \|d X₂\| | 378580221225987379200, 69 bits | same |
| c* = −C/L | 972/55296 = 9/512 | 55296 = 2¹¹3³, 972 = 2²3⁵, so 9/512; 4096·9/512 = 72 (factor 2¹²) |
| 𝒯_geom = −(2πi)⁻¹⁰/243 | +1/(248832 π¹⁰) | i¹⁰ = −1, so +1/(243·2¹⁰ π¹⁰) = +1/(248832 π¹⁰) |
| 144 × 0.53–0.72 s | 1.3–1.7 min | 1.27–1.73 min (but see FINDING-001) |
| P₀, max\|P_r\|, lcm of denominators | −12873/5, 2050952/5, 10 | same (from `d9-mixed-result.json`) |

Signs. sgn c* = sgn(K₅U)·sgn(ħ_f²/ħ²)·sgn(𝒯_geom) = (−1)(−1)(+1) = +1 *(checked against REPORT-classical-sign §1 l. 38 and COMPARISON-sign FINAL)*. Before the first readout the factors were (−1)(+1)(−1), so the registered +72 had the same sign. The two corrections of 26 November flip once each, as the note says *(checked: consistent with ADDENDUM-04, COMPARISON-sign, COMPARISON-pairing)*. With N·A₂ = c·N·P and b³ = −c, the package convention gives b³ = −9/512 *(checked: readout.py, README)*.

### 2. Replay from the planned evidence only (checked)

- **Copy.** I copied the 378 planned "publish" files into `replay/` with the workspace layout. All 378 match the plan's size and SHA-256; none is missing.
- **Steps 1–8.** I ran them as in PROOF-S3 §5, with the `one` wrapper, from `replay/work/`. Outputs are in `replay-out/`.
- **Step 4b.** I used the referenced public `certificates.zip`, symlinked to `work/s3-run-p345/staging/inputs/` as the draft README says (SHA-256 a66f69e4… verified), and python-flint 0.9.0. I installed it in the VM home, outside the shared folder.

| Step | Result | Transcript SHA-256 (mine) | Same as the original? |
|---|---|---|---|
| 1 seals | 11/11 OK | 062557a5… | identical file |
| 2 L1 certificate | "identical", exit 0 | 7101862c… | identical file |
| 3 collections | 4 hashes; SHA256SUMS-67108819 and -67108777 6/6 OK each; 6720/6720 at p₃, p₄; RUN-INFO | 1df27039… | identical after normalising paths |
| (extra) p₁ results/SHA256SUMS | 18/18 OK | — | — |
| (extra) p₂ results/SHA256SUMS | all non-unit files OK; the 6,720 `units/` entries are absent (archive not yet made) | — | — |
| 4 readouts p₂, p₃ | one hypothesis passes; c = 22413303, 26869742 | 43d79fd0… | OUT-2.json, OUT-3.json byte-identical (ee73d3aa…, 833c7fbf…) |
| 4 at p₄ | "no detector for the prime 67108777", exit 1 | — | as in the original |
| 4b p₄ | rank 230, dimension 32; rebuilt detector 5b92be11… equals the controller's; all arrays equal the runner's; c = 20840421 | 97873c84… | OUT-4.json byte-identical (5c433d23…) |
| 5 G1 consume.py | `VERDICT: lifted; c = 9/512; all 31 conditions hold over Q`, exit 0 | 63dc4a21… | identical after normalising paths; SUMMARY-p1-p4.json byte-identical (32ada281…) |
| 6 char0 --recover | exit 0 | — | RECOVERED-p1-p4.json byte-identical (f1aa6ca2…) |
| 7 agreement | 262 262 True | 35411b2d… | identical file |
| 8 self-tests | 39 of 39, 20 of 20 | 492b85d3… | identical file |

The planned evidence is complete and self-contained for steps 1–8 *(checked)*, given the referenced `certificates.zip` and three caveats:
- the commands need the `one` wrapper (FINDING-011);
- `run-step4b.sh` needs two lines changed before it can run in the mirror (FINDING-011);
- after the proposed redactions, steps 1 and 3 and TRANSCRIPTS.sha256 will not pass as printed (FINDING-006).

### 3. A third implementation of the final step (`tools/audit_recompute.py`, `tools/audit_detector.py`; checked)

I wrote this from the note's definitions, not from `consume.py` or `four_prime_bound.py`:
1. sum the orientation-2 slots over the five shapes at each prime;
2. scale by d and take the centred CRT representative modulo M₄;
3. build N = primitive(u_k·ℓ) exactly from the two static inputs;
4. project over Q.

Results:
- **Recovery.** All 262 values lie within B (max 69 bits). They equal G1's `Y` and char0's `numerators`, and the stored rational rows.
- **Projection.** N·P has 32 nonzero entries; the pivot is row 0; c = **9/512**; **0 of 31 conditions fail**; there is 1 distinct ratio over the 32 rows; c mod pᵢ equals the four readout residues.
- **Exchange law at p₁.** The raw even sums X_{s,1} + X_{s,2} ≡ 0 on all rows for every shape. At p₂–p₄ the orientation-1 slots are zero (one-orientation runs).
- **Detector.** At all four primes, including the controller-rebuilt and runner-staged detectors at p₄: N·M_p ≡ 0, rank N = 32, rank D(J) mod p = **230**, and P mod p equals the package column. Rank 230 mod p is a lower bound for the rank over Q, which matches B's exact 230. B's exact rank remains *reported*.

So the theorem N·A₂ = (9/512)·N·P over Q is *checked* by three implementations, given T1–T3. The PDF text is identical to my own rebuild from `src/` (0 errors, 0 overfull boxes).

### 4. Evidence pointers

All 156 `\ev{}` pointers resolve: 149 to planned files or folders or public `I8/` files, and 7 relative to `work/` (FINDING-009). Every `E/…` path in the claims file is planned.

### 5. Registration history (brief item 1)

The required facts are present:
- the preregistration and Addenda 01–04 came before any result;
- 9/512 was derived after the first readout and carries no preregistration credit (said clearly, in bold, §3.2);
- p₂ was predicted in Addendum 05 before its readout;
- p₃ and p₄ were predicted in CONTROLLER-GO-P4 (file time 06:02:57Z; its header says 06:05Z): p₃ after its run started, p₄ before its launch.

The note's sources and times match the files *(checked)*. Missing or suggestive are the original −72 and the sign flips, the post-p₁ registration of the read A₂, the p₂ timing, and "blind" (FINDING-004). Note also that the controller's FOLLOWUP-001 and TWISTED-STATUS-ADDENDUM-02 say the shape signs were preregistered, which PREREGISTRATION-S3 and Addenda 01–04 do not bear out.

### 6. Scope (brief item 1)

[line withheld: describes ongoing blind work]

### 7. Public drafts (brief item 3)

- The four DIFFS reproduce exactly against the current public files. Hashes of the drafts, note and claims file match RELEASE-ITEMS *(checked)*.
- No public text claims cancellation.
- The README bullet omits T3 ("static inputs") from the trust base; the 1-papers row includes it (nit).
- "Registered read" in README, two-loop README and claims: see FINDING-004(b).
- Claims: FINDING-005.

### 8. Evidence plan and redactions (brief item 4)

- [line withheld: describes ongoing blind work]
  - [line withheld: describes ongoing blind work]
  - [line withheld: describes ongoing blind work]
  - [line withheld: describes ongoing blind work]
  - [line withheld: describes ongoing blind work]
- [line withheld: describes ongoing blind work]
- **Excluded categories.** No STATE, lock or heartbeat files, no nohup output, no `.so` files. The only private-correspondence candidate is the twisted note (optional).
- **Redaction policy.** Sound in outline: relative paths, a REDACTED-HASHES.tsv, frozen package files unchanged, and dead-link markers. But it has gaps and an inconsistent name rule (FINDING-007), and it breaks replay seals (FINDING-006).

## What I did not check

- **T1 itself.** I did not inspect the package's formulas, kernel or integral formula, and did not recompute any work unit. The goldens, self-tests and placement-check are *reported*, apart from the numbers I read off their outputs.
- **T2.** I did not unpack or hash the p₃ and p₄ unit archives, the p₁ `i8theta-OUT.tar.gz`, or the p₂ `units/` (the archive is not yet made).
- **The proofs of L1, L6 and L7.** I read their statements and the audit verdicts. I checked the numbers they quote and that the L1 certificate replays, not the arguments themselves.
- **The derivation of 9/512 and its sign.** Only arithmetic and consistency between the files; no physics re-derivation. I checked CPY eqs. (1.1)–(1.3) online (arXiv PDF).
- **Redaction candidates.** I did not decide the 123 manual candidates of REDACTIONS §3 one by one. The 118 automatic rows were checked only for coverage and form, not applied.
- **Not yet produced.** The public PROOF-S3 version, REDACTED-HASHES.tsv, `*.original` manifests and the p₂ unit archive do not exist yet. They need a check once made, ideally a rerun of the replay on the redacted mirror.
- **Name counts.** I did not check the U and S columns of EVIDENCE-PLAN line by line. My own word-boundary scan finds "Urs" on 32 lines in 25 files and "Schreiber" on 0.
- **The twisted note** (group F, optional), and the two-loop paper beyond §9.5.

## Housekeeping

Files I created, all in `work/audit-s3-release/`:
- `STATE.json`;
- `outbox/FINDING-001…017.md` and this report;
- `tools/` (copy_mirror.py, arith.py, audit_recompute.py, audit_detector.py, check_ev.py, check_redactions.py, redaction_vs_seals.py, run-step4b-mirror.sh);
- `replay/`, the mirror copy (33.9 MB), with a symlink `replay/work/s3-run-p345/staging/inputs/certificates.zip` → public `I8/2-evidence/order-three-code/certificates.zip`;
- `replay-out/`;
- `_to_delete/testlink`, a stray test symlink I made while testing; it can be deleted.

Outside the shared folder, in the VM home: python-flint in `~/flintlib`, scratch copies in `~/scratch`.
