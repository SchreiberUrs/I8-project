# Sources of the companion article on the two-loop BV anomaly

The [article](../../I8-quantum-twisting-paper.pdf) dated 21 December 2026 has 53 pages in the checked build. Results were obtained by AI agents under human direction. No human expert review has taken place.

Build in a fresh copy of this directory with pdfLaTeX. No external scientific data or shell escape is needed.

```sh
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
```

The checked build used TeX Live 2025/dev (Debian), SOURCE_DATE_EPOCH=1797854400 and FORCE_SOURCE_DATE=1. Pagination and PDF hashes may depend on the TeX installation. For the evidence inventory see [the comparison guide](../../../2-evidence/two-loop/quantum-comparison/README.md).

Appendix A maps the results used by the [existence article](../../I8-beta3-paper.pdf). Section 15 uses the graph ratio from that article in an application. The earlier sections establish the comparison independently of that ratio.
