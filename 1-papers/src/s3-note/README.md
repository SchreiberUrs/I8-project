# Sources of I8-two-loop-S3-note.pdf

Build: `pdflatex main && bibtex main && pdflatex main && pdflatex main` (pdfTeX, TeX Live 2022 or later; packages as in the two-loop paper). The seals table `seals-table.tex` is generated from the evidence manifest by `../tools/make_seals_table.py` and is included here.

`main.tex` inputs `sec-*.tex` and `app-seals.tex`; the bibliography is `references.bib`.
Evidence paths in the text (`\ev{...}`) are relative to `2-evidence/two-loop/s3-over-Q/` of the public record, which mirrors the project workspace; paths beginning with `I8/` are files of the public record itself.
No third-party PDFs are included; cited works are referenced only.
