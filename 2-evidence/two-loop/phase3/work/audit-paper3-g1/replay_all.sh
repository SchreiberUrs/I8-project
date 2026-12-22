#!/bin/bash
# Replay of the G1 audit computations (paper 3, group 1).  Run from this folder:  bash replay_all.sh
# Needs Python >= 3.10 with numpy, sympy, mpmath, python-flint  (pip install numpy sympy mpmath python-flint).
# Runtimes measured on a 2-core cloud container: total ~8 min; peak memory 2.5 GB (g12_superspace_rank.py), others < 1 GB.
set -e
mkdir -p out
run(){ echo "== $1"; python3 -B scripts/$1 > out/${1%.py}.log 2>&1 && tail -n 3 out/${1%.py}.log; }
run g11_counting.py            # G1.1 bookkeeping, seconds
run g12_pole_polynomial.py     # G1.2 Newton conversion + B1 linear algebra, seconds
run g12_superspace_rank.py     # G1.2 state sums (float64), ~1 min
run g12_superspace_fit.py      # G1.2 fit vs B1 table
run g12_superspace_exact.py    # G1.2 exact CRT certificate, ~6 min
run g13_clifford.py            # G1.3 traces, projector, valence-3 coefficient, witness structure, ~1 min
run g13_pentagon.py            # G1.3 exact pentagon cut (python-flint), ~2 min
run g13_pentagon_angular.py    # G1.3 angular mean (float64 fit), ~1 min
run g14_degree13.py            # G1.4 degree count, seconds
run g15_vacuum_residues.py     # G1.5 residues, IBP, dimension shift, double-box pole, ~2 min
echo "ALL DONE"
