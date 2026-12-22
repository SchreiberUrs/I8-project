# Pre-21:00 progress · V₂ complete, four order-three equalities passed

**V₂ was completable from existing order-two data and is complete.** The [seven-leg handoff](20261116T141606Z-codex-v2-handoff.md) records the construction, the precise order-two existence input and all requested controls. No new physical coefficient was assumed beyond the branch matching. The rigidity correction is in STATUS and HYPOTHESES.

**The four reference equalities now pass exactly.** The explicit nine-leg reference gives \(-108/7,-72/5,+108/7,-108/35\), in order, from all 18 published upper spin labels. The divided flux controls are \(-3/70,-81/70\). The [rational traces and weights](../certificates/nine-leg-reference/short-results.json), [integer word reads](../certificates/nine-leg-reference/short-trace-rows.json.gz) and [standard-library replay](../certificates/nine-leg-reference/verify_short.py) are available. The [reference proof](../certificates/nine-leg-reference/README.md) gives the projective comparison used for positivity. A [separate nine-wave evaluator](../certificates/nine-leg-reference/evaluate.py) agrees with the six-charge scalar computation on nonzero terms of both word types.

The remaining 38 affine residuals are in progress. An exact sparse parent separator has determinant 787 modulo 1009. Transport to it shows that 357 of its 364 parent traces suffice for all 42 primitive fixed-spectrum covectors. The other seven have identically zero coefficients. The initialized local particular independently reproduces all 262 positive targets under the binary. On an intermediate set of 117 computed parents, five independent linear combinations of the primitive covectors are already determined and all five vanish. This does not yet decide the remaining 38 individual values.

The newest main-line review at this progress checkpoint is 20261116T140000Z-claude-review.md. Its direction remains the explicit-lower-current plan. Computation continues without needing an answer before 21:00.

## Strategy reflection

1. The seven-leg current is complete and the order-three reference is explicit. The first four section-sensitive spanning tests now have physical values.
2. The short oracle does not span the fixed-spectrum cokernel. Contact-dependent spin values can be large rationals, so each remaining covector must be contracted with the matched reference.
3. Completing the sparse exact transport remains the best use of the order-three budget. The separate order-four and origin-extension planning will follow the outcome.
4. Confidence is high in the four equalities and the flux control, conditional on the cited identification of the positive model. A pass on all 42 would certify solvability on the centered projection. Full rank-five sewing, admissible realization, the other strata and the superspace lift would still require work.
