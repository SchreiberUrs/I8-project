# Sources of I8-two-loop-paper.pdf
Build: `pdflatex main && bibtex main && pdflatex main && pdflatex main` (pdfTeX, TeX Live; no extra files needed).
`main.tex` inputs the `sec-*.tex` and `app-*.tex` files; the bibliography is `references.bib`.
Evidence paths in the text are relative to `../../../2-evidence/two-loop/phase3/` unless they begin with `I8/`.
No third-party PDFs are included; cited works are referenced only.
