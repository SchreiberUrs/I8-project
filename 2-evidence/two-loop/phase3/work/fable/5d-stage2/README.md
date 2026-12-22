# 5D stage 2 — inputs and the first three numbers: package

Answer to `BRIEF-5d-stage2.md` (20 November 2026). Start with `REPORT-5d-stage2.md` (verdict first);
`REPORT-5d-stage2.pdf` is the same text typeset.

## Contents

| Path | What it is |
|---|---|
| `REPORT-5d-stage2.md`, `.pdf` | the report |
| `inputs/conventions.json` | S1: basis, metric, gamma matrices, symplectic form, ε, one-particle states, supercharges, action normalization, BV data and what is not provided |
| `inputs/polarizations.json` | S1: explicit polarization vectors on L + L* + C e for the three reference momenta |
| `inputs/three_point.json` | S1/S2: the complete supersymmetric three-point functions of degree 2 (classical cubic) and degree 4 (seed of S₁), with fermions, and the normalization constants against the Lagrangian |
| `inputs/S1_bosonic_onshell.json` | S2: the bosonic on-shell Lagrangian terms with three-point content, as derived from arXiv:2311.00679 |
| `scripts/lib5d.py` | exact Clifford algebra, kinematics, spinor-helicity variables, modular linear algebra |
| `scripts/onshell3.py`, `seeds_common.py`, `pert.py` | three-point on-shell superspace; Lagrangian vertices on plane waves |
| `scripts/onshell4.py`, `ward4.py` | four-point polynomial tensors, evaluation over a prime field, the differential Q |
| `scripts/10_conventions.py` | checks and writes `conventions.json` |
| `scripts/11_polarizations.py` | checks and writes `polarizations.json` |
| `scripts/20_three_point_structures.py` | all covariant and supersymmetric three-point structures by degree, with statistics |
| `scripts/21_three_point_seeds.py` | number 3: seeds of S₁ against supersymmetry, arXiv:2201.04690 and the earlier script 05 |
| `scripts/40_ward_cohomology.py` | number 1: Ward cohomology H⁰, H¹ at four points, weights 2 to 6, R-charge sectors 0 and 2 |
| `scripts/41_four_graviton_count.py` | validation of the model: four independent four-graviton contacts with eight derivatives |
| `scripts/42_weight_six_contacts.py` | the three supersymmetric quartic contacts of weight six and their four-graviton components |
| `scripts/50_ceiling.py` | number 2: weight ceiling and balance, 11D against 5D |
| `outputs/*.log`, `outputs/*.json` | logs and machine-readable results of every run quoted in the report |
| `run_all.sh` | replay |

## Replay

    ./run_all.sh            # everything quoted in the report; about 12 minutes on one core

Requirements: Python 3 with `numpy` and `sympy` (sympy is used only for one symbolic determinant in script 10).
No network access and no other input. Third-party PDFs are not part of the package.

## Exactness

* Scripts 10, 11, 20, 21, 50: exact rational arithmetic. Kernels in script 20 are first found over a prime field and
  then lifted to rationals and verified exactly.
* Scripts 40, 41, 42: ranks over the prime field F_P, P = 2147483629, at random rational kinematics. The number of
  points is doubled until every rank is stable. These are ranks of evaluation matrices; the report states what
  follows from them and under which premises. Every run of script 40 checks: homogeneity of each monomial list
  under rescaling of the spinors; Q² = 0; Q(C⁰) inside the enumerated C¹; stability of all ranks.
* Pattern spaces with more than 2500 monomials are first compressed into random block sums (`ward4.py`); the
  number of blocks is kept at least 1.25 times the rank found.
