# Sources of the third-order existence article, revision 14

The [article](../../I8-beta3-paper.pdf) dated 21 December 2026 has 108 pages in the checked build. Results were obtained by AI agents under human direction. No human expert review has taken place.

Build in a fresh copy of this directory with pdfLaTeX and BibTeX. No external scientific data or shell escape is needed.

```sh
pdflatex -no-shell-escape -halt-on-error main.tex
bibtex main
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
```

The checked build used TeX Live 2025/dev (Debian), SOURCE_DATE_EPOCH=1797854400 and FORCE_SOURCE_DATE=1. Pagination and PDF hashes may depend on the TeX installation. For the evidence inventory see [the comparison guide](../../../2-evidence/two-loop/quantum-comparison/README.md).

The Appendix F supplement, unchanged from revision 13, is included separately in this directory. It does not enter the LaTeX build. See Appendix G for the statement-by-statement correspondence with the [companion](../../I8-quantum-twisting-paper.pdf).
