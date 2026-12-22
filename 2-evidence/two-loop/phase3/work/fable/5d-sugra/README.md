# 5D minimal supergravity with A∧tr(R∧R) as a control for the I8 machinery — package

Answer to `BRIEF-5d-sugra.md` (20 November 2026). Start with `REPORT-5d.md` (verdict first). `REPORT-5d.pdf` is
the same text typeset.

## Contents

| File | What it is |
|---|---|
| `REPORT-5d.md`, `REPORT-5d.pdf` | the report |
| `run_all.sh` | replays every computation and rewrites `outputs/*.log` (about 45 s on one core) |
| `scripts/00_counting.py` | weight equation, sectors (L, j), state and component counts, size proxies for the forecast |
| `scripts/01_theta_residues.py` | two-loop theta-graph residues R_D(a,b,c) in the normalization of paper 3; D = 5 tables; marker identity |
| `scripts/02_gram_threshold.py` | rank-threshold formula of §6.3 of the toy report: Schur complement, isotropic average, finite remainders for D = 3, 5, 11 |
| `scripts/03_evanescent_counts.py` | number of independent contractions of 2, 3, 4 Weyl tensors in D = 3…9 (ranks over a prime field) |
| `scripts/04_bv_auxiliary_toy.py` | exact BV model: off-shell deformation linear in β, on-shell tower S₁, S₂, S₃ with (S₁,S₂) = −sS₃ ≠ 0 |
| `scripts/05_spin_plane_seed.py` | 5D gamma-matrix trace obstruction, isotropic planes of C⁵, the three-point seed of A∧tr(R∧R) |
| `outputs/*.log` | the logs quoted in the report |

## Requirements

Python 3 with `sympy`, `mpmath`, `numpy`. No network access, no other input.

    ./run_all.sh

Every script prints PASS/FAIL lines and ends with `ALL CHECKS PASSED` where it has assertions. Scripts 00 and 03
end with a table instead.

## What is exact and what is not

All arithmetic is exact (rationals, Gaussian rationals, or integers modulo the prime 1000003) except the
numerical cross-check of six residues in script 01, which compares the closed form with a quadrature to ten digits.
Script 03 uses random Weyl tensors over a prime field; the ranks are lower bounds that are stable under doubling
the number of contractions and reproduce the known generic values, and are reported as computed ranks, not as a
proof.

Nothing in this package computes anything in five-dimensional supergravity itself beyond free kinematics and the
lowest-order Chern–Simons vertex. The scripts check the general statements the report relies on. The report says
which of its statements are computed, which rest on the literature, and which are estimates.
