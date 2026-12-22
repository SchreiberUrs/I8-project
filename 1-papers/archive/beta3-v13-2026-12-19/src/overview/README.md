# Sources of the project overview

The 19 December 2026 revision of [the overview](../../I8-project-overview.pdf) has 36 pages. Sections 2.2, 3 and 4 explain the structural result in revision 13 of the β³ article, its proof inputs and the scope of independent checks. See especially §§4.8–4.9 and [the claim index](../../../2-evidence/CLAIMS.yaml).

## Building the PDF

In a fresh working copy of this directory run

```
pdflatex -no-shell-escape -halt-on-error main.tex
biber main
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
```

The inputs are `main.tex` and `references.bib`. Use a matching biblatex and Biber pair. The release build used biblatex 3.20, Biber 2.20, `SOURCE_DATE_EPOCH=1797713700` and `FORCE_SOURCE_DATE=1`. PDF metadata and pagination can vary with the TeX installation.

Earlier versions are in `overview-release_26-12-18.zip` (18 December) and `1-papers_26-11-22.zip` (original overview) at the project root.
