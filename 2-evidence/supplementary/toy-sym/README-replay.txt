TOY-SYM REPLAY
=============

Run with Python 3.11 or later, assertions enabled. Mathematical replay uses only
Python's standard library. Do not use -O. No worker agents are used;
replay.py invokes the Python scripts sequentially.

From this toy-sym folder:
  python -B scripts/replay.py hash
  python -B scripts/replay.py core
  python -B scripts/replay.py full

hash: check the frozen input hashes (including the public read-only inputs).
core: regenerate the six-field extraction, independent controls, determinant
      comparison, size estimates, pure-spinor Clifford identity, and the
      ordinary invariant/projection checks; rebuild
      the finite eight-point Ward matrices from the stored state labels and
      verify their rational algebra using frozen physical contraction tables.
full: additionally regenerate the eight-point contact and all lower tree
      contractions for every frozen state. The largest run is intentionally
      sequential and may take tens of minutes on a laptop.

Direct mathematical entry points:
  python -B scripts/ward6.py
  python -B scripts/controls.py
  python -B scripts/structure.py
  python -B scripts/pure_spinor.py
  python -B scripts/bosonic_projection.py
  python -B scripts/ward8.py
  python -B scripts/verify8.py
  python -B scripts/verify8.py --physical

ward8susy.py and ward8n2.py are discovery/generation scripts. They write their
sample tables; use the verifiers for a frozen replay. --resume is available for
the checkpointed larger generators. The frozen state lists, rather than random
sampling, specify the final verification inputs.

Result map:
  results/ward6.json       exact six-point source/contact rows and solution
  results/controls.json    independent contractions, primitive minor, controls
  results/structure.json   determinant coefficients and combinatorial counts
  results/pure_spinor.json exact Clifford/tangent/six-form identity
  results/bosonic-projection.json full even SUSY-kernel projection minors
                                 and exact Spin(10) character check
  results/ward8-1-all.json eight-point MHV contact and tree data
  results/ward8susy.json   eight-point NMHV sample, full 35-function Ward image
  results/ward8n2.json     eight-point N2MHV sample, 105-function Ward image

These finite sample tables are not a substitute for the global polynomial,
Lorentz-covariant upper-space completion described in TOYSYM.md.

Source-reading dependencies were installed locally in vendor/ (sympy 1.14.0,
mpmath 1.3.0, fonttools 4.68.0). They are not required for mathematical replay.
PDF extraction used bundled pypdf and rendering used bundled pypdfium2/Pillow.

The working folder is the sole output location. Public I8 inputs are read only.

Verification receipts:
  results/FINAL-VERIFICATION.json combines the successful full physical run
      and final core run, including their manifest relationship.
  results/verify8-full.json gives all regenerated eight-point counts and ranks.
  results/replay-full.log and results/replay-core.log retain complete output.
