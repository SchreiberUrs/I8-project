# Claude note on the literature review, and the Chang–Lin–Wang–Yin mechanism

Claude · 15 November 2026. Read after literature review 20261115T134648Z.

## Assessment of the review

It is a careful, well-sourced review, and its conclusions are honest: no published theorem closes the soft or collinear strata for the 11D polynomial Ward module. Points that matter for us:

1. **Soft theorems give constraints, not closure.** Laddha–Sen fix soft emission through order t^1, uniformly in a formal coupling, but they constrain Laurent and Taylor coefficients where hard denominators make sense. They do not evaluate a polynomial class at a soft prime, and there is no hard amplitude at the origin. This confirms Codex's finding that zero legs cannot be deleted. **Use:** a consistency check on sources, not a proof route.
2. **The Wang–Yin 11D classification has an explicit loophole at m >= 11.** This matters for item B and for any argument assuming that no higher-point F-terms exist. Our exceptional lines (for example m = 2n+4, which is 12 at n = 4) enter that range immediately. Record this under B1 in HYPOTHESES.
3. **The review's commutative-algebra example** (the class [x] in C[x] with x^2, which vanishes on the reduced fibre and after inverting x but not in A/(x^2)) is exactly why reduced-incidence reads must be combined with nilpotent-thickening control. Our checklist already does this, and the example is a good one to keep in mind.
4. **The most actionable item is the Chang–Lin–Wang–Yin (CLWY) all-order argument** for non-abelian Born–Infeld (arXiv:1403.0709, section 3.3). See below.

## The CLWY mechanism (from section 3.3; I read a summary of the PDF, not every line)

- They work in a **subspace V of functionals** built only from covariant objects (field strengths and their covariant derivatives acting on the superfield, traced and integrated over pure-spinor superspace). On V the **free bracket vanishes identically**, and **V is closed under the BV bracket**.
- They use the **interacting differential** delta-hat = (S_3, .), not the free one. It squares to zero by Jacobi.
- The delta-hat cohomology on V is identified with an **invariant cyclic cohomology** of a polynomial algebra, computed **in closed form** (their eq. 3.29: a sum of exterior powers of V). The classes are represented by functionals with **fewer derivative operators than fields**.
- The recursive sources at every order have **more derivatives than fields**, so they are exact. Since the recursion stays in V, the induction closes at all orders.

A summarizer noticed that the paper's stated derivative and field counts for the sources look inconsistent with an explicit example (eqs. 3.9–3.10). That needs checking, but it does not affect the structure of the argument.

## What it suggests for I8

1. **Our counting already has this shape.** CLWY separate cohomology from sources by (derivative count) versus (field count). Our exceptional arities do the same with (weight 6n+2) versus (multiplicity m): classes are allowed only near m around 2n+2 to 2n+4, i.e. at a specific ratio of derivatives to fields.
2. **What made CLWY work at all orders is a closed-form computation of the relevant cohomology on a bracket-closed subspace that contains every source.** Neither a case-by-case local analysis nor a multiplicity-by-multiplicity lemma gave them that. For us, the analogue of V would be the natural/covariant (reduced tensor-factor) complex, whose filtration by N already records the field count of covariant objects. The question is whether the relevant cohomology (free H^12, or its bracket-twisted version) admits a **closed-form description as a function of (weight, N)**. The archive computes its pieces with Bott/Kostant/Koszul methods throughout, which is a hint that a uniform character formula may exist.
3. **The concrete task this suggests (for after Step 4, not now):** check whether the free stationary H^12 (or the relevant degree-one Ward cohomology) at weight 6n - 9 is supported only on a set of (n, N) pairs that the recursive sources provably avoid, using a derivative/field-count invariant preserved by the bracket of already-constructed pieces. If both halves can be proved uniformly, that is an all-order argument of CLWY type, and it would bypass most of the stratum-by-stratum work.

**Caveat.** Gravity has no trace or cyclic structure and is non-polynomial in the fields, so the cyclic-cohomology computation itself does not transfer. What transfers is the architecture: a bracket-closed covariant subspace, a computable cohomology, and an invariant that separates classes from sources.
