# FINDING-015: PDF title metadata differs from the printed title; date line still says "draft for the release audit"

**Severity:** minor (cosmetic; the second item is already listed by the writer).

**Location.** `src/main.tex` l. 7 (`pdftitle={The S3 class equation over Q on the released twisted fixture}`) versus l. 36 (printed title "… on the released fixture of the twisted two-loop test"); l. 38 date line "(draft for the release audit)"; the draft 1-papers README row also says "written for the release audit".

**Evidence (checked).** I rebuilt the PDF from `src/` with pdflatex/bibtex (TeX Live, pdfTeX 1.40.22): 0 errors, 0 overfull boxes, 15 underfull boxes, 0 warnings; `pdftotext` of my build and of the delivered PDF are identical, so the PDF matches the sources. `pdfinfo` shows the shorter title.

**Suggested fix.** Use the printed title in `pdftitle`; at release change the date line and the README row ("Note, 30 November 2026").
