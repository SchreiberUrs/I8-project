# Toy-model calibration of the odd-dimensional two-loop "O(ε) × 1/ε" mechanism — files

    REPORT-toy-model.md     the report (verdict first)
    REPORT-toy-model.pdf    the same report typeset (convenience copy)
    README.md               this file
    scripts/                replayable computations (Python 3 + sympy + mpmath; no other dependency)
    outputs/                logs produced by scripts/run_all.sh on my machine (reference output)
    INTERIM-NOTES-1.md      interim note sent during the work (superseded by the report)

## How to run

    pip install sympy mpmath          # tested with Python 3.13, sympy 1.14.0, mpmath 1.3.0
    cd scripts
    sh run_all.sh                     # under a minute on one core; writes ../outputs/*.log

or run any script on its own, e.g. `python3 02_modelA_sqed3.py`. All algebra is exact (rational numbers,
rational functions of d). Floating point is used only in `01_masters.py`, to compare closed forms with
numerical integrals.

## What each script does and prints

| script | content | what it prints |
|---|---|---|
| `engine.py` | Library. Exact reduction of two-loop vacuum integrals with the sunset/theta skeleton in d Euclidean dimensions to two masters: the sunset I(m1,m2,m3) and the tadpole A(m). Partial fractions, tensor reduction of tadpole products, ε-expansion. Coefficients are exact rational functions of d. | nothing (imported) |
| `01_masters.py` | Verifies the masters: exact Γ-function formula for I(M,0,0) and its Laurent expansion at d = 3 − 2ε; mass dependence of the sunset (numerical position-space check); the reduction engine against direct numerical integration of a finite integrand with numerator; one-loop moments. | six PASS lines |
| `02_modelA_sqed3.py` | **Model A** (N=1 SQED₃). Seven two-loop vacuum diagrams on the Higgs flat direction in R_ξ gauge, symbolic D_s (trace of the Kronecker delta on vector indices) and ξ = a². | each reduced diagram; the exact total V₂ = (D_s − 3)·e²·[−M² I(M,M,0) − ½A(M)² + ½A(M)A(aM)]; check against the known two-loop mass counterterm of the 3D abelian Higgs model; DRED: V₂ = 0; naive continuation: V₂ = e⁴v²/(32π²) |
| `03_modelA_integrand_check.py` | Independent check of the seven integrands of script 02 by brute force: explicit gamma matrices and index sums in integer dimensions n = 2,…,6, random rational momenta. | one line per n, then PASS |
| `04_modelA_projected.py` | Model A in the projected-interaction ('t Hooft–Veltman/Breitenlohner–Maison type) continuation (scheme H). Validates the UV-pole extraction rule against script 02 diagram by diagram; validates the averaging over evanescent directions (ranks 2, 4, 6); computes the pole coefficient P_H(d) and the finite local term. | the validations (PASS), P_H(d), and V₂[H] = (1733/1680 + 113ξ/560 − ξ²/20)·e⁴v²/(16π²) |
| `05_modelB_csmatter.py` | **Model B** (N=1 Chern–Simons–matter, W = 0). Seven two-loop vacuum diagrams on the flat direction; one-loop mass of the modulino; the two-loop Ward identity V₂ = ½(W₁′)²; prescriptions DRED, N1, N2 and the cyclic continuation CYC; both signs σ of the gaugino mass. | each reduced diagram; V₂[DRED] = −(2σ+1)/2·(M/κ)·A(M)² exact in d; m_χ = 3M/(4πκ); table of V₂, ½(W₁′)² and their difference for every prescription |
| `06_modelB_integrand_check.py` | Independent check for Model B in n = 3: gauge and fermion propagators are exact inverses of the kinetic kernels; the seven integrands and the modulino self-energy against Pauli matrices and the explicit ε-tensor. | PASS |
| `07_modelA_sector.py` | Enumerates the antifield-independent ghost-number-one monomial types of Model A at two-loop order by dimension and loop counting. | the list of candidates |
| `08_free_module_check.py` | Exact linear algebra for the cohomological statement of REPORT §5.2 in the smallest example with two supercharges (one superfield in one dimension): dim H¹ of the Wess–Zumino complex (A) for off-shell functionals, (B) on the stationary surface. | (A) H¹ = 0 for field numbers 1–4 and all weights tested; (B) nonzero classes on shell |
| `run_all.sh` | Runs 01–08 and stores the logs in `../outputs/`. | last two lines of each log |

## Conventions (see also the docstrings)

* Euclidean signature, d = 3 − 2ε, measure ∫_p = μ^{2ε}(e^γ/4π)^ε ∫ d^d p/(2π)^d.
* A(m) = ∫_p 1/(p²+m²) = −m/(4π) + O(ε);  I(m₁,m₂,m₃) = [1/(4ε) + ½ + ln(μ/(m₁+m₂+m₃))]/(16π²) + O(ε).
* Momenta on the three lines of the sunset: k + l + q = 0, x = k², y = l², z = q²; `Den(v, msq)` stands for 1/(v + msq).
* Model A: M = e v is the mass of the vector multiplet for φ = v/√2. Model B: M = v²/κ.
