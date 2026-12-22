# Two-loop question, Phase 2: literature check

Claude, 17 Nov 2026. A literature memo for the I8 two-loop line (claim T2-cancellation-condition, open items open-chi9 and open-two-loop). Statements marked **[lit]** are taken from the cited sources; **[obs]** marks our own observations, which need checking. Sources are listed at the end.

## Summary

1. **The two-loop divergence sits exactly at the obstruction's order, and its residue is known.** In dimensional regularization (D = 11 − 2ε), the two-loop four-point amplitude of 11D supergravity has a simple 1/ε pole whose counterterm is ∂¹²R⁴, i.e. order ℓ¹⁸ **[lit]**. It has no one-loop subdivergences, since one-loop logarithms occur only in even D **[lit/obs]**. The residue is explicit **[lit]**:

   ΔI₂|pole = (κ/2)⁶ · 1/(48 ε (4π)¹¹) · π/5791500 · [438(s⁶+t⁶+u⁶) − 53 s²t²u²] · (stu M₄^tree).

   Here stu M₄^tree is the linearized R⁴ superstructure, and the bracket is a combination of the two symmetric sextics. Consequently the M-theory four-graviton amplitude contains a scheme-independent s⁶ log(−s) term at ℓ¹⁸.
2. **No nonlinear completion of this counterterm has been constructed.** Deser–Seminara built the linearized bosonic four-point invariant and asserted that a full supersymmetric completion "must exist", without constructing it **[lit]**. The Phase 4 question (does the counterterm complete to ten fields with zero Λ-read?) is open in the literature.
3. **A two-loop supersymmetry anomaly is not excluded by cohomology.** The common lore "no anomalies in odd dimensions" concerns chiral, gauge and duality anomalies **[lit]**. **[obs]** The project's own theorem O3-theorem-I shows that H¹ of the undeformed BRST differential at weight 18 contains a nonzero class, the obstruction itself. So pure 11D supergravity has a nontrivial candidate supersymmetry anomaly exactly at two-loop order. We have not found this observation in the literature, and it is worth stating explicitly in the overview.
4. **Regulators.**
   - Dimensional regularization breaks supersymmetry **[lit]**.
   - Dimensional reduction (DRED, Siegel 1979) is supersymmetric in practice, but it is inconsistent in its naive form (Siegel 1980), through identities involving the Levi-Civita tensor and Fierz rearrangements **[lit]**.
   - Stöckinger (2005) gave a consistent formulation with a quantum action principle, in which any breaking is a computable evanescent insertion **[lit]**.
   - Chakraborty–Moch (March 2026) traced the long-standing three-loop DRED "failure" in N=2 super-Yang–Mills to the Levi-Civita treatment, and placed the first such issue for N=4 at five loops **[lit]**.
   - **[obs]** For us the danger spot is the parity-odd sector: the C∧G∧G Chern–Simons term and C∧I₈ carry ε₁₁. A two-loop anomaly in a DRED-type scheme, if any, would most plausibly come from there. *Next check:* is the Λ-read of the obstruction parity-even or parity-odd?
5. **Manifestly supersymmetric frameworks exist on the amplitude side.**
   - The unitarity-built two-loop four-point amplitude is stu M₄^tree times scalar integrals, valid in D dimensions as a reduction of 11D, hence manifestly supersymmetric to all orders in ε **[lit]**.
   - The pure-spinor BV formulation of 11D supergravity (Cederwall 2010) gives loop diagrams with manifest supersymmetry (Cederwall–Karlsson 2013) **[lit]**. Its regularization has not been worked out for anomaly questions.
   - These are the natural starting points for a Phase 3 argument that q₂ = 0.
6. **Loop counting depends on the scheme.** In cutoff regularization (Green–Kwon–Vanhove 1999) the M-theory R⁴ coefficient is a renormalized one-loop counterterm, c₁ = 2π²/3 − (4π/3)(Λℓ₁₁)³ **[lit]**. One-loop counterterm insertions cancel the two-loop subdivergences **[lit]**. So the separation "classical β-tower versus loops" is clean only in a scheme without power divergences, such as dimensional regularization.
   - **[obs]** There, the ℓ¹⁸ quantum effects of pure supergravity are purely two-loop. One loop with one R⁴ insertion is ℓ¹⁵; one loop with two R⁴ insertions, or with one D⁶R⁴ insertion, is ℓ²¹.
   - The Gate A analysis should state this scheme choice explicitly. This settles the loop-counting risk raised in the long-term plan, provided Gate A works in such a scheme.
7. **No precedent found** for a perturbative cancellation between a classical higher-derivative tower and a loop anomaly in 11D. Known anomaly mechanisms in M-theory are topological or global: C∧X₈ and M5-brane anomaly inflow; Hořava–Witten boundaries **[lit]**.

## Relevance to the running first-order agent

**[lit]** Hyakutake–Ogushi (hep-th/0508204, hep-th/0601092) report that the Noether method in 11D leaves *two* R⁴ superinvariant candidates, "essentially two parameters". Their bosonic parts match the type IIA combinations t₈t₈R⁴ + (1/4!)ε₁₁ε₁₁R⁴ and t₈t₈R⁴ − (1/12)ε₁₁t₈AR⁴. Peeters–Vanhove–Westerberg (hep-th/0010182) supersymmetrized the anomaly-related term. Any first-order uniqueness theorem must address this two-parameter claim: reproduce it, show one combination is trivial or obstructed, or locate the difference in assumptions (e.g. a partial Noether check versus full BV cohomology).

## Consequences for the plan

- **Phase 3 (q₂ = 0 via a supersymmetric scheme).** Most promising: a two-loop DRED-type or unitarity scheme in which supersymmetric Ward identities hold to all orders in ε, with special care for ε₁₁ terms. First step: decide whether the Λ-read of the obstruction lives in the parity-odd sector. If it is parity-even, a standard DRED argument may suffice.
- **Phase 4 (counterterm completion).** The input is now explicit: the residue's sextic is 438(s⁶+t⁶+u⁶) − 53s²t²u². Two possible routes:
  - **Full superspace.** In 11D, d³²θ has dimension 16 and ∂¹²R⁴ has dimension 20, so the integrand needs dimension 4, e.g. quartic in the dimension-one superfield (G₄). **[obs]** Whether this combination is a full-superspace integral decides whether it completes automatically. Caveat: some full-superspace integrals vanish identically (the D=4 superspace volume does).
  - **The project's weight-18 machinery.** If the completion is obstructed, Λ of that obstruction times the pole coefficient gives a concrete candidate for q₂.

## Sources

- Z. Bern, L. Dixon, D.C. Dunbar, M. Perelstein, J.S. Rozowsky, *On the relationship between Yang–Mills theory and gravity and its implication for ultraviolet divergences*, Nucl. Phys. B530 (1998) 401, https://arxiv.org/abs/hep-th/9802162
- S. Deser, D. Seminara, *Tree amplitudes and two-loop counterterms in D=11 supergravity*, https://arxiv.org/pdf/hep-th/0002241 (eq. 26); *Counterterms/M-theory corrections to D=11 supergravity*, https://arxiv.org/html/hep-th/9812136
- M.B. Green, H. Kwon, P. Vanhove, *Two loops in eleven dimensions*, https://arxiv.org/abs/hep-th/9910055
- G. Bossard, K.S. Stelle, *The ultraviolet problem in supergravity* (2025), https://arxiv.org/html/2503.01648
- D. Stöckinger, *Regularization by dimensional reduction: consistency, quantum action principle, and supersymmetry*, https://arxiv.org/abs/hep-ph/0503129
- M. Chakraborty, S.-O. Moch, *Dimensional reduction is supersymmetric at three loops* (2026), https://arxiv.org/pdf/2603.02892v1
- M. Cederwall, A. Karlsson, *Loop amplitudes in maximal supergravity with manifest supersymmetry*, https://arxiv.org/pdf/1212.5175
- G. Barnich, F. Brandt, M. Henneaux, *Local BRST cohomology in gauge theories*, https://arxiv.org/pdf/hep-th/0002245
- G. Bossard, P.S. Howe, K.S. Stelle et al., *The vanishing volume of D=4 superspace*, https://arxiv.org/html/1105.6087
- Y. Hyakutake, S. Ogushi, https://arxiv.org/abs/hep-th/0508204v2 and https://arxiv.org/abs/hep-th/0601092
- K. Peeters, P. Vanhove, A. Westerberg, https://arxiv.org/pdf/hep-th/0010182
- P. Hořava, E. Witten, *Eleven-dimensional supergravity on a manifold with boundary*, https://arxiv.org/pdf/hep-th/9603142
