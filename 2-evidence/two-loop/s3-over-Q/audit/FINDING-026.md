# FINDING-026: the path redactions do not achieve what the README says. The same local paths stay in protected twins, in published archives and in one rewritten line; the test tool also changes line endings

**Severity:** should fix (FOLLOWUP-001 item 5, "that all path rewrites are relative"; the s3-over-Q README's statement is not true of the released set).

**Location.** `REDACTIONS.md` §2a/§2b and policy 1; draft `drafts/2-evidence/two-loop/s3-over-Q/README.md` l. 44 ("Local absolute paths into the workspace were rewritten relative to this folder …") and l. 29 (Records); HANDOFF session 2, FINDING-007 row ("all automatic rewrites relative to the evidence root or `I8/`; the only exceptions are `~/` … and `<user>`").

**Evidence (checked, S3 auditor, on my redacted mirror `replay-2/`, with the 85 §2a rows applied line-exactly; all 85 "old" texts match the files, two of them by the "[…]" prefix).**
1. **A rewrite that stays absolute.** `work/char0/outbox/RUN-PLAN-primes.md` l. 24 becomes `W="${W:-/mnt/c/Users/<user>/Dropbox/nLab materials/I8-workspace}"`: an absolute path into the workspace, with the cloud-sync folder. This contradicts policy 1 and the handoff. `s3-run-p2/RUN-LOG.md` l. 25 uses `/home/<user>` where every other row uses `~/`.
2. **Unredacted twins of redacted files.** Originally the pairs are byte-identical:
   - `s3-run-p2/RUN-LOG.md` and `s3-run-p2/results/RUN-LOG.md`;
   - `s3-run/RUN-LOG.md` and `s3-run/results/RUN-LOG.md`;
   - `s3-run-p2/INTEGRITY.txt` and `s3-run-p2/results/INTEGRITY.txt`.
   The first of each pair is rewritten (§2a); the `results/` twin is declined (§2b, run manifest) and is published with the same 26 + 4 + 1 lines unchanged (`C:\Users\us13\Dropbox\nLab materials\…`, `/home/us13/…`). So these rewrites remove nothing from the release, and they break the twins' identity.
3. **Unredacted copies inside published archives.** `s3-run-p345/S3-67108819-o2.tar.gz` and `p4/S3-67108777-o2.tar.gz` (protected: step 3 checks them) contain `operator-s3p3.py` and `operator-s3p4.py` with 7 local-path occurrences each, plus `READOUT-*.txt` (2 each). The loose `operator-s3p3.py` and `operator-s3p4.py` are rewritten (§2a, 3 lines each).
4. **The protected files keep their paths.** The 35 declined lines in 7 files (§2b) keep `us13`, `Dropbox` and WSL paths. The README mentions only the `WORK=` lines of the two run scripts (l. 29); its Redactions paragraph says the opposite (l. 44).
5. **Line endings.** The writer's test redaction (`tools/copy_mirror_test.py`, which reads files in text mode) turned CRLF into LF in the whole of `s3-run/RUN-LOG.md`, `s3-run/VERIFY.log` and `s3-run-p2/INTEGRITY.txt`. Its test mirror differs from my line-exact application only by these CRs. If the controller applies the redactions with that tool, these files change beyond the listed lines.

**Suggested fix.** Decide one rule and say it.
- (a) Keep the protected originals, and do **not** rewrite their unprotected twins or the loose copies of archived files. Then policy 1 applies only to files with no protected twin, and the README says: "local paths remain in the run manifests' files, in the archives and in operator records (list)".
- (b) Or accept that the release contains the operator's local paths and user name, and drop the path rewrites altogether. That also removes four of the five broken transcript seals.

Either way:
- fix item 1;
- replace README l. 44 by an exact sentence;
- apply any rewrite byte-exactly (open with `newline=''` or in binary), so that only the listed lines change.
