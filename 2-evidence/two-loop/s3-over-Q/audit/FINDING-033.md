# FINDING-033: erratum to my own second pass, now published in `audit/`: the two-loop paper's "The cost of each reading" is §7.9, not §7.10

**Severity:** minor (erratum in the published audit record; the note itself is right).

**Location.** Published drafts `drafts/2-evidence/two-loop/s3-over-Q/audit/AUDIT-S3-release-2.md` l. 128 ("I read §1, §7.10 ('cost of each reading')") and `audit/FINDING-022.md` l. 12, 13, 14 and 18 ("§7.10"). The same in my originals in `outbox/`.

**Evidence (checked, S3 auditor, third pass).** `pdftotext -layout I8/1-papers/I8-two-loop-paper.pdf`: the table of contents lists "7.9 The cost of each reading … 47", and the heading on p. 47 reads "7.9 The cost of each reading". In `I8/1-papers/src/two-loop/sec-tests.tex` it is the ninth `\subsection` of §7 (l. 144, `sec:perreading`). In pass 2 I miscounted. The line numbers I gave (l. 145, 162, 170) are right, and so are the quotations.

The writer noticed this and cites §7.9 in the note (§1.1 ¶3, §1.2). The note is therefore right, and the published audit record now disagrees with it.

**Suggested fix.** Under decision D, the reports are published unchanged except for withheld lines, so do not edit them. Add a one-line erratum where readers of `audit/` will see it, for example at the end of `audit/WITHHELD.md` or in this third report (which the controller adds to `audit/`): "Erratum (third pass): in AUDIT-S3-release-2.md l. 128 and FINDING-022, '§7.10' of the two-loop paper should read '§7.9' (The cost of each reading)."
