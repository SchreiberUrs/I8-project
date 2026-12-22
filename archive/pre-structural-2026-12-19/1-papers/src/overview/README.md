# Sources of the project overview

`main.tex` and `references.bib` produce `../../I8-project-overview.pdf`, the project overview as rewritten on 18 December 2026.

Build with pdflatex and biber, from this folder:

    pdflatex main
    biber main
    pdflatex main
    pdflatex main

The document uses biblatex with the biber backend. The previous version of the overview (24 November 2026) is in the archive `1-papers_26-11-22.zip` in the top folder.
