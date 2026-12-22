#!/bin/sh
# G3b audit replay. Run from I8-workspace/work/audit-paper3-g3b. Each step < 45 s. Writes only into out/ and the two hash lists.
set -e
D9="../../../I8/2-evidence/provenance/collab/certificates/order3-diagnostics/ordinary-transfer/D9-ordinary-ten-wave.zip"
python3 -B scripts/g3b_point.py "$D9" out/g3b-point.json
python3 -B scripts/g3b_linalg.py out/g3b-linalg.json
python3 -B scripts/g3b_spin3.py out/g3b-spin3.json ../../loop/two-loop-B/work/B9-zero-recoil.json
python3 -B scripts/g3b_clifford.py ../../loop/two-loop-A/work/A0015-ward-line.json out/g3b-clifford-quartets.json quartets
python3 -B scripts/g3b_clifford.py ../../loop/two-loop-A/work/A0015-ward-line.json out/g3b-clifford-fock.json fock
python3 -B scripts/g3b_gram_filter.py out/g3b-gram-filter.json
python3 -B scripts/g3b_arith.py ../../loop/two-loop-A/work/A0013-block-price.json ../../loop/two-loop-A/work/A0013-transfer-sensitivity.json out/g3b-arith.json
python3 -B scripts/g3b_oldnew_check.py AUDIT-paper3-g3b.md snapshot/paper3-src ../paper3/src out/g3b-oldnew.json
python3 -B scripts/g3b_apply_patch.py AUDIT-paper3-g3b.md snapshot/paper3-src out/patched-src
cp ../paper3/src/references.bib out/patched-src/
(cd out/patched-src && pdflatex -interaction=nonstopmode -halt-on-error main.tex >/dev/null && bibtex main >/dev/null; pdflatex -interaction=nonstopmode -halt-on-error main.tex >/dev/null && pdflatex -interaction=nonstopmode -halt-on-error main.tex >/dev/null && grep "Output written" main.log)
python3 -B scripts/g3b_hashes.py .
