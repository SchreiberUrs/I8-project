# Build the second-superinvariant note

From this directory run:

~~~sh
tectonic second-superinvariant.tex
~~~

With the standard LaTeX resources already cached, use `tectonic --only-cached second-superinvariant.tex`. The result is a five-page A4 file named `second-superinvariant.pdf`. The .tex file is self-contained. No bibliography database, figures or project data are needed to compile it.

The published PDF is the sealed v4 build. Engine metadata and creation timestamps can change the binary digest on a later rebuild. The original source and PDF hashes are in the evidence collection under `history/COMMIT-note-4-15-v4.txt`.

The [public evidence index](../../../2-evidence/supplementary/second-superinvariant/README.md) maps the original citations to the files in the public supplement. The sign check is in `checks/check_related_forms.py`, the amplitude verdict in `verdicts/VERDICT-second-invariant.md`, and the superspace memo and cross-audit in `superspace/`.
