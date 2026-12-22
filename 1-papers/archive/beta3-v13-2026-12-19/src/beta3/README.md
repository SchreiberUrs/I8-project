# LaTeX source of I8-beta3-paper.pdf

Revision 13, 19 December 2026. The article remains an AI-generated draft under human direction and awaits human expert review.

## Build

Run the following from this directory in a fresh working copy with pdfTeX and BibTeX installed. The article builds without shell escape or any external data.

```
pdflatex -no-shell-escape -halt-on-error main.tex
bibtex main
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
```

The main file inputs `sec-*.tex` and `app-*.tex`. The bibliography is `references.bib`. The deposited PDF has 87 pages. The build used TeX Live 2025, `SOURCE_DATE_EPOCH=1797711900` and `FORCE_SOURCE_DATE=1`. PDF identifiers and metadata may vary across environments.

## Revision and evidence

Section 2.3 distinguishes rational graph data from their complexification and separates the detector argument from the injection into unrestricted integrated cohomology. Theorem F.1 identifies the positive obstruction line through the strict image. Propositions F.2 and F.3 address the adjoint target and seven-current. Section F.3 gives the scope of independent verification.

The notes cited by letter in Appendix F, three small verification programs, their logs and a manifest are in `appendix-F.zip` in this directory. Extract it to consult the notes. It is optional for compilation.

Appendix E describes the original evidence. See `../../../2-evidence/two-loop/beta3/README.md`, the numbered releases in `../../../2-evidence/two-loop/beta3/record/` and the original checks in `../../../2-evidence/two-loop/beta3/checks/`.

The preceding PDF and complete source tree are archived under `../../archive/beta3-v12-2026-12-18/`. The original dated release archive is preserved at `../../../beta3-release_26-12-18.zip`.

## SHA-256

```
6fab72f44c5efc94ee742a312562617b717a8c3f16339ccfc51cec96b403659d  I8-beta3-paper.pdf
3ec698e298221853ce8ce2e2ec204fb1e8beedb89ce77c3b7a27e7496a82dc95  app-change.tex
a486e7693b9dc9d564d94bb7c78ad8415f234e72948db3e3713def6b2b85dfff  app-evidence.tex
56e51c7bb669684ca2d5d408af076e5df21627dfcb39022ad7b8127dafe2443a  app-group.tex
21a414255197ae9fd73ae95e741bf7bf1faeeb12a31b01092f631ec9bb6001da  app-ident.tex
c6aa8154565a9fea2566f2a6b8aac7cea5befda6ca6f4e70a58e12ea802d5291  app-structure.tex
c830aa7c499ef468e050e675a4a1e6fb71891a5f5af3392b3b9b4783cbeb4ed3  app-tree.tex
233ee46e1bf55b647c72f80711cf70f4f884f6e66a04dd3957f830febe39af95  appendix-F.zip
187faa67672c4584f67a2b55b78e995f4a66bcc91d38b5f302c0003b97f90df8  main.tex
057c31cb66c8a4fc43ae05a1bba2341e6eab389751ce777e6d3dc581244b1f92  references.bib
1dd1d4ac6330e6a1b1693a740b6ab65e2ef650b28a88aee66a5eacdfa4664be9  sec-arity.tex
9a30420c3b1060114e507d20ba8fa3ed950abf7174a6eee6727f81f09395e0cf  sec-graph.tex
3785cb9b7c233bc142c3fcad26f60f11ac76d58ea232aa768a0956e91179942d  sec-intro.tex
23dedb76510f4150a2780c946169a8f8cf4abf19bda3a6f0f0ad01fdef0cf040  sec-line.tex
401458a870c4537fda62267c1e3783c4c13ad2507e2c854fe8fa0c064b881056  sec-setting.tex
630e78e3eea4b02e91694c070829f1b43c9ec298b333128f3f196d27267d3d42  sec-transport.tex
```
