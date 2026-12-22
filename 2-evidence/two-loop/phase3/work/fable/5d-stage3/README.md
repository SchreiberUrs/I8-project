# 5d-stage3 — the five-point Ward complex at degree 8

Answer to `BRIEF-5d-stage3.md` (21 November 2026). Start with `REPORT-5d-stage3.md` (or the PDF); the verdict is in §0.

## Contents

| path | content |
|------|---------|
| `REPORT-5d-stage3.md`, `.pdf` | the report |
| `scripts/onshelln.py` | generator list, monomial enumeration and vectorized evaluation at four and five points |
| `scripts/wardn.py` | antisymmetrized bases, orbit reduction, block compression, row sketches, the complex |
| `scripts/59_validate_evaluator.py` | evaluator against a slow Grassmann-algebra reference; exactness of the modular matrix product |
| `scripts/60_ward_cohomology.py` | H⁰ and H¹: `python3 60_ward_cohomology.py n D0 [r] [seed] [blocks]` |
| `scripts/61_span_checks.py` | convention independence of the enumerated spaces; orbit reduction against all monomials |
| `scripts/lib5d.py`, `scripts/onshell4.py` | unchanged from stage 2: kinematics, Clifford algebra, evaluation points, the operator Q |
| `outputs/*.log`, `outputs/ward_*.json` | logs of all runs and the dimensions and ranks quoted in the report |
| `run_all.sh` | replays everything from a clean state |

D0 is the spinor degree at ghost number zero: twice the momentum degree. Relative weight = D0/2 − 2.

## Running

    pip install numpy python-flint
    ./run_all.sh            # about 80 minutes on two cores

Without python-flint the scripts fall back to a numpy elimination, which is adequate up to degree 7 only.
Single runs of scripts 60 and 61 keep their bases in `cache/` next to `scripts/` (or in `$WARD_CACHE`).
`run_all.sh` points `WARD_CACHE` to a fresh temporary directory, so it recomputes everything from scratch.

## Exactness

All ranks are over the prime field F_P, P = 2147483629, at random rational kinematics. Every run of script 60
checks: homogeneity of each monomial list under rescaling of the spinors; Sym(m') = ± Sym(m) on sampled pairs of the
orbit reduction; Q² = 0; Q(C⁰) inside the enumerated C¹; independence of the bases on the common points; and that
all ranks are unchanged when the number of points is doubled. The statements that follow from these ranks, and the
premises (M1)–(M4) under which they are read, are in the report.

No third-party material is included.
