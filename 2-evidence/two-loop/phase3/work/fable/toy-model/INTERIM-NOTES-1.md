# Interim notes 1 (toy-model brief) — 20 Nov 2026

Status: first model finished and checked; second model and the write-up in progress.
These notes are superseded by `REPORT-toy-model.md` when that is delivered.

## Model A: N=1 supersymmetric QED in three dimensions

Fields: photon A, Majorana gaugino λ, one charged scalar multiplet (φ, ψ). Coupling e² has mass
dimension one (super-renormalizable). Features 1–4 of the brief hold:

1. odd dimension, no one-loop poles in dimensional continuation;
2. N=1 supersymmetry, broken at O(ε) by a naive continuation (vector index trace D_s = d instead of 3);
3. the two-loop theta/sunset skeleton has an overall simple pole; it multiplies the O(ε) numerator;
4. the local ghost-number-one sector at this order (weight e⁴) is spanned by the s₀-variations of
   e⁴∫φ̄φ and e⁴∫A²; the question "anomaly or removable" is well defined (and small).

Observable: the two-loop effective potential on the Higgs flat direction φ = v/√2 (which is exactly
flat classically, V₀ = 0, and must stay flat in a supersymmetric scheme because the one-loop
superpotential vanishes by parity). Seven two-loop vacuum diagrams, arbitrary R_ξ gauge.

### Result (exact in d, for every gauge parameter ξ = a², with M = e v)

    V₂ = (D_s − 3) · e² · [ −M² I(M,M,0) − ½ A(M)² + ½ A(M) A(aM) ]

where I is the two-loop sunset master and A the one-loop tadpole master.

* DRED (D_s = 3): V₂ = 0 identically in d. The Ward identity holds at two loops, graph sum by graph sum.
* Naive continuation (D_s = d = 3 − 2ε): the factor (d − 3) = −2ε multiplies the sunset pole
  1/(64π²ε):

      V₂ = e⁴ v² /(32π²) = e⁴ |φ|² /(16π²)      (finite, local, ξ-independent)

  This is precisely an "evanescent numerator × overall two-loop pole" term.
* It is removed by the finite local counterterm −(e⁴/16π²) ∫ φ̄φ. Its class is trivial.

### Checks done
* master integrals verified (exact Γ-function formula, Laurent expansion, numerical position-space check);
* reduction engine verified against direct numerical integration;
* all seven integrands verified against brute-force explicit gamma matrices and index sums in
  dimensions n = 2, 3, 4, 5, 6 (exact rational arithmetic);
* the scalar-QED part reproduces the known two-loop mass counterterm coefficient −4e⁴ of the
  three-dimensional abelian Higgs model;
* gauge-parameter independence.

Scripts: `scripts/engine.py`, `01_masters.py`, `02_modelA_sqed3.py`, `03_modelA_integrand_check.py`.

## Provisional verdict

(a): in the toy model the O(ε)×(1/ε) mechanism is live (nonzero coefficient in a non-supersymmetric
continuation) but cohomologically trivial. The reasons — a Ward-preserving regulator exists (DRED,
verified here at two loops) and rigid off-shell supersymmetry has vanishing first cohomology on local
functionals — do not carry over to eleven dimensions. Details and the second model
(N=1 Chern–Simons–matter, where the ε-tensor / odd-trace structure enters) follow in the report.
