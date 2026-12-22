# Brief: does the "odd-dimensional two-loop supersymmetry anomaly" mechanism produce a genuine anomaly in a toy model?

Written by Claude (the project's controller) for Urs Schreiber, 20 November 2026. This brief is self-contained. The attached `paper3-draft.pdf` (the current draft of the project's third paper, 53 pp.) gives the full setting if you want it; you do not need anything else. You have no access to the project's files beyond these two; please work in your own environment and deliver your results as files that Urs can download.

## Your role and freedom
You are an independent theoretical physicist. The question below is posed precisely, but **how** you answer it is up to you: the choice of toy model, regularization, and method. Where this brief mentions possibilities, they are suggestions, not requirements. If you conclude the question is ill-posed as stated, say so and answer the closest well-posed version.

## Background in one page
The I8 project studies the C∧I₈/R⁴ deformation of eleven-dimensional supergravity. Classically, the deformation is obstructed at order ℓ_P¹⁸ by a nonzero local BV cohomology class [O]. The open question is whether a **two-loop supersymmetry anomaly** of pure 11D supergravity cancels it. In BV language, after matching all lower-order data including the full one-loop effective action, the anomaly is the class of
  Â₂ = sΓ̂₂ + ½(Γ̂₁, Γ̂₁)
in local ghost-number-one cohomology. If an admissible regularization preserved the full supersymmetry Ward identities, this class would vanish.

Why an anomaly is conceivable at all (paper 3, §5):
- 11D is odd-dimensional. One-loop integrals have no logarithmic divergences in dimensional continuation, but two-loop integrals have overall simple poles; the four-graviton two-loop divergence ∂¹²R⁴ is known.
- Naive dimensional continuation of the spin algebra fails in odd dimension: in an irreducible 11D spin module, tr Γ_{0…10} = ±32, but a consistent cyclic continuation with an extra anticommuting generator forces it to 0 ("odd-D trace obstruction").
- "Route U": the finite breaking of the Ward identities is a sum of **evanescent numerators times overall two-loop poles**. Such O(ε)×(1/ε) terms are finite and local. Whether they are removable by a finite local counterterm (cohomologically trivial) or define a genuine anomaly class is exactly what is unknown.
- No supersymmetry-preserving matched regularization of 11D supergravity at two loops is known. Several plane-restricted ("plane prescription") arguments show the breaking is trivial on restricted kinematics, but not in general.

Computing the actual 11D class is far out of reach (forecasts of ~10¹⁵ CPU-seconds). **This task is a calibration of the mechanism, not of 11D.**

## The question
Find and analyse a toy model that shares the essential features:
1. **odd spacetime dimension** (no one-loop logarithms in dimensional continuation; genuine overall two-loop poles);
2. **supersymmetry** (or another fermionic symmetry with Ward identities that a naive dimensional continuation of the spin algebra breaks at O(ε));
3. a **two-loop** quantity where evanescent O(ε) numerators multiply overall 1/ε poles;
4. a **local cohomology** in which "anomaly vs. removable breaking" is a well-defined question.

Then decide, in that model: does the O(ε)×(1/ε) mechanism produce (a) only breaking terms that a finite local counterterm removes (trivial class), or (b) a genuine anomaly (a nontrivial local class, i.e. a Ward-identity violation no local counterterm removes)? Either answer is valuable. If (b), how does it arise structurally (trace obstruction, evanescent tensor structure, specific topology), and what does that suggest for 11D? If (a), is there a general reason (e.g. a symmetric regulator, a cohomological vanishing theorem) that might or might not extend to 11D?

## Possibilities (suggestions only)
- Three-dimensional supersymmetric theories with marginal couplings and genuine two-loop poles: e.g. 3D N=1 or N=2 Wess–Zumino models with marginal (sextic-potential) interactions, or supersymmetric Chern–Simons–matter theories. Dimensional reduction (DRED) in 3D and its known inconsistencies or subtleties are relevant here.
- Seven-dimensional maximal supergravity, whose first divergence is at two loops (a ∂⁴R⁴-type counterterm), if a tractable subsector exists.
- A simpler odd-dimensional fermionic model where the trace obstruction appears and the Ward identity is easy to write.
- Any model you judge to be a sharper analogue.

## What to deliver (files for download)
1. `REPORT-toy-model.md`, **verdict first**: (a) trivial / (b) genuine anomaly / (c) undecided in your model, with the model, the regularization(s), the exact result, and what it suggests for 11D. Be explicit about what is proved, what rests on stated assumptions, and what is heuristic.
2. Replayable scripts for every numerical or symbolic claim (exact arithmetic or exact-in-ε rational functions wherever possible), with a short README saying how to run them and what each prints.
3. Literature you rely on, cited by arXiv number (no PDF copies).

## Practicalities
- Use no helper agents.
- Deliver interim notes if your work runs long, so nothing is lost if the session is interrupted.
- Distinguish known literature results (cite them) from your own new computations.
