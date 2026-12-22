# FINDING-037: the README's instructions for the §3 replays leave out what a reader needs: sympy and mpmath, no `python3 -I` for calibration-F, and the seeds

**Severity:** minor. Every listed replay reproduces once these are known (see below).

**Location.** `drafts/2-evidence/two-loop/s3-over-Q/README.md` l. 28 (requirements: "Python 3.10 with numpy; `python-flint` 0.9.0 only for step 4b; `gcc` only for the package self-test") and l. 34 (bullet "Replays of the target determinations").

**Checked (S3 auditor, third pass)** on a copy of the planned evidence (`replay-3-scratch/`), one core, nice 19. Python 3.10.12, numpy 2.2.6, sympy 1.14.0, mpmath 1.3.0. All outputs were compared with the released files:
- `audit-units/`: `audit_units.py` and `followup1_checks.py` give byte-identical `*_out.json`. `speeds_trace_frame.py` with `HOME` set to a folder that holds the public `A2-clifford-lab.py` at the stated path, as the README says, also gives byte-identical output.
- `orientation/`: `check_normalization.py`, `check_calibration.py` (with `rows_000.json`), `check_pairing.py` and `check_ghost_background.py` all exit 0 with "passed".
- `orientation-F/work/`: `p_measure.py`, `s_tree.py 1`, `s_density.py 1` and `8`, and `s_sorting.py 3` and `14` all reproduce their `.out` files byte for byte.
- `calibration-F/code/`: all 8 scripts reproduce their JSON byte for byte, except the run time in `toy11_form.json` (39.5 s against 38.0 s).
- `link-term/check_classical_sign_c.py`: passes.
- G1: `G1_c4_identity.py 7` and `2311` reproduce their `.out` files; `s4_I8_vs_X8.py` gives 0 for all eight identities.

**What the README does not say.**
1. **sympy and mpmath** are needed by `s4_I8_vs_X8.py`, by the three `orientation-F` scripts other than `p_measure.py`, and by 7 of the 8 `calibration-F` scripts. Line 28 lists only numpy.
2. **`python3 -I` breaks five calibration-F scripts.** `toy11_A`, `toy11_BC`, `toy11_ctrl`, `toy11_form` and `toy20` do `from engine import …` without adding their folder to `sys.path`. Under `-I`, which note §8 uses throughout, they stop with `ModuleNotFoundError: No module named 'engine'`. Run them with `python3 -B` from `code/`. (The orientation scripts add their own folder and run under `-I`.)
3. **Seeds.** The README gives only "`s_tree.py` takes the seed 1". `s_density.py` and `s_sorting.py` also require a seed; the released outputs are for seeds 1 and 8, and 3 and 14 (file names `*_seedN.out`).
4. `toy11_form.py` takes about 40 s; the others take seconds.

**Suggested fix.** In the bullet: "Requirements for these replays: numpy, sympy and mpmath (tested with sympy 1.14.0, mpmath 1.3.0). Run the `calibration-F/code/` scripts with `python3 -B` from that folder (not `-I`; they import `engine.py`). `s_density.py` and `s_sorting.py` take a seed (released: 1, 8 and 3, 14), and `s_tree.py` the seed 1."
