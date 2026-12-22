# Sources of the third-order existence article, revision 15

The [article](../../I8-beta3-paper.pdf) dated 22 December 2026 has 122 pages in the checked build. Results were obtained by AI agents under human direction. No human expert review has taken place.

Build in a fresh copy of this directory with pdfLaTeX and BibTeX. No external scientific data or shell escape is needed.

```sh
pdflatex -no-shell-escape -halt-on-error main.tex
bibtex main
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
```

The checked build used TeX Live 2023 (Debian) in a sandbox without network or shell escape; SOURCE_DATE_EPOCH was not set, so the PDF hash records the build time. Pagination and PDF hashes may depend on the TeX installation. For the evidence see [the β³ evidence guide](../../../2-evidence/two-loop/beta3/README.md) and [the comparison guide](../../../2-evidence/two-loop/quantum-comparison/README.md).

Revision 15 changes the presentation, not the mathematics. The inputs are named in words instead of letters (the letters remain as anchors in the source macros of `main.tex` and never print), §1.4 states what is proved and on what it rests, §2.6 tabulates every input with its kind and status, and each status line uses one vocabulary: proved here; proved in the companion; proved in the research record; computed exactly (replayable); certified by modular rank bounds; pending; choice; identification. Appendix E now points to the public comparison archives and to the reruns of 22 December 2026. Theorem, section and appendix numbers are those of revision 14. The one notation change is the transport map 𝔱_tw of Proposition 6.8, formerly written with the subscript M6. [Revision 14](../../archive/beta3-v14-2026-12-21/I8-beta3-paper.pdf) is archived.

The Appendix F supplement, unchanged since revision 13, is included separately in this directory. It does not enter the LaTeX build. See Appendix G for the statement-by-statement correspondence with the [companion](../../I8-quantum-twisting-paper.pdf).
