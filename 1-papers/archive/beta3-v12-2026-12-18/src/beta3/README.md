# Sources of I8-beta3-paper.pdf

Build: `pdflatex main && bibtex main && pdflatex main && pdflatex main` (pdfTeX, TeX Live; no shell escape, no extra files needed).

`main.tex` inputs the `sec-*.tex` and `app-*.tex` files; the bibliography is `references.bib`.

These are the sources of the version frozen on 18 December 2026 (v12). It differs from v11, which the project's expert AI agent reviewed, only in its title. Not reviewed by human experts.

Evidence pointers in the text have the form `R<N> dir/FILE`. They refer to the numbered research releases `I8-round<N>.zip` of the project, as explained in Appendix E. Releases R9–R19 are nested in R20. The 66 cited releases are in `../../../2-evidence/two-loop/beta3/record/`; see `../../../2-evidence/two-loop/beta3/README.md`.

Appendix E's "checks made for this article" (the folder `checks/` there) are in `../../../2-evidence/two-loop/beta3/checks/`.

No third-party PDFs are included; cited works are referenced only.
