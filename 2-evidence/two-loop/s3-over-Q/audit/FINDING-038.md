# FINDING-038: in the published audit reports, the withheld-line markers break a Markdown table and merge into neighbouring list items; one remaining line refers to a withheld list

**Severity:** minor (presentation of the published audit record; content and listing are correct).

**Checked (S3 auditor, third pass).** I compared `drafts/…/s3-over-Q/audit/` with my originals in `outbox/` byte for byte:
- `FINDING-001`, `003` … `032` are identical;
- `FINDING-002` is absent, and nothing quotes it;
- the two reports have the same number of lines as the originals (161, 154). They differ exactly in the 9 + 7 lines that `WITHHELD.md` lists (AUDIT-S3-release.md l. 8, 19, 118, 130–135; AUDIT-S3-release-2.md l. 31, 101–105, 108). Each such line is replaced by the marker, with its leading spaces kept.

So `WITHHELD.md` is complete and nothing else changed. My blind-keyword scan of `audit/` finds no blind keyword (details in the final report).

**What goes wrong when rendered.**
1. **Tables.** AUDIT-S3-release.md l. 19 and AUDIT-S3-release-2.md l. 31 were table rows (`| 002 | … |`). The bare marker line ends the table. In GitHub-style Markdown, every row after it (003–017 in pass 1's findings table; 003–017, the nits and ALERT-002 in pass 2's verdict table) is then shown as raw `| … |` text, not as a table.
2. **List items.** The replaced lines that began with `- ` (pass 1 l. 8, 130, 135; pass 2 l. 101) or `  - ` (pass 1 l. 131–134; pass 2 l. 102–105) lost their list marker, because only the indentation was kept. A line without a marker directly after a list item is a lazy continuation, so the marker text is appended to the previous bullet. For example, pass 1 §Verdict: "**Ready after the listed fixes.** [line withheld …]" runs on into one paragraph, and the following "- **Should fix** …" list starts after it.
3. **Orphaned line.** AUDIT-S3-release-2.md §4 now reads "[withheld] … [withheld] / - the other keywords give 0 hits." "The other keywords" refers to the withheld list. The line is harmless, but it reads oddly; it could be withheld with the others or left as is with a footnote in WITHHELD.md.

**Suggested fix.** Keep each line's Markdown structure and replace only its content:
- table rows → `| 002 | [line withheld: describes ongoing blind work] | | |` (same number of cells);
- list items → `- [line withheld: …]` / `  - [line withheld: …]`.

Record in `WITHHELD.md` that the marker keeps the row or list syntax of the original line. This is still "nothing else changed" in substance, and the line numbers stay the same.
