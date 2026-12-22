# Sources of the companion article on the two-loop BV anomaly

The [article](../../I8-quantum-twisting-paper.pdf) dated 21 December 2026, revised 22 December 2026, has 55 pages in the checked build. The revision states statuses in words, adds Proposition 3.4(f) on the reality of the stationary reduction and names the archive of every pointer; statement numbers are unchanged. The 21 December edition is kept in [the archive](../../archive/quantum-twisting-2026-12-21/ARCHIVE.md). Results were obtained by AI agents under human direction. No human expert review has taken place.

Build in a fresh copy of this directory with pdfLaTeX. No external scientific data or shell escape is needed.

```sh
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
```

The checked build of the revision used pdfTeX 1.40.25 (TeX Live 2023, Debian), three passes with shell escape off. Pagination and PDF hashes may depend on the TeX installation. For the evidence inventory see [the comparison guide](../../../2-evidence/two-loop/quantum-comparison/README.md).

Appendix A maps the results used by the [existence article](../../I8-beta3-paper.pdf). Section 15 uses the graph ratio from that article in an application. The earlier sections establish the comparison independently of that ratio.
