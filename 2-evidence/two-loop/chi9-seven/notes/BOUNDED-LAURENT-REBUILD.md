# Bounded Laurent reconstruction of the hook diagnostic

The original full Q(t) sextic construction did not finish. Its status is retained separately in SOURCE-HOOK-RF-ATTEMPT-STATUS.json. The new attempt replaces unbounded rational functions by rational Laurent jets with explicit error orders. This is an attempt to recover a candidate-formula diagnostic, not the missing global a7/J7/U7 system.

## Precision discipline

EXACT-LAURENT-JET.py represents t^v p(t)+O(t^(v+N)), with p stored as an exact rational power series of precision N. Addition aligns valuations and keeps the smaller absolute precision. Multiplication and division propagate the corresponding error order after normalizing a nonzero leading coefficient. A series with all known coefficients zero remains an unknown O(t^k), distinct from an identically zero input. A coefficient read at or beyond the stated error order raises an error. No floating arithmetic is used.

CHECK-LAURENT-PRECISION.py cross-multiplies the computed jets against exact numerator/denominator polynomials for 480 arithmetic operations on 120 rational functions. All 7,448 coefficients asserted known agree. This includes poles, cancellation, powers and division. The full sextic expression, including physical exchange terms, also agrees in all 4,900 supported or zero state slots at the exact frame-428 control.

## Native covariant products

In both saved hook geometries the four left spinor rows have orders (-1,0,0,-1), and all four residual rows have order zero. Write D_left=diag(t^-1,1,1,t^-1). In the stored symplectic convention,

    D_left J D_left = t^-1 J,     det(D_left)=t^-2.

For arbitrary constant diagonal row scales satisfying D_left J D_left=f J, the covariants T,C,D,E scale by

    det(D_left) * r_i*r_j * f^e,     e=0,1,2,2.

The determinant part consumes every row of (L;R_i;R_j) once. Each additional symplectic contraction contributes f. This proves the row-scaling identity used by the implementation. CHECK-LAURENT-CONFORMAL.py independently verifies all 102,384 covariant entries on a rational fixture with nontrivial left and residual scales. Thus the covariant products may be computed as native FLINT power series after stripping the known row poles, then returned to Laurent jets with the stated offsets.

The first unoptimized bounded runs were replaced after these controls passed. Their absence of an output is not a vanishing result. The native implementation retains every raw sector, the central exchanges, the physical Fourier/parity conversion and the full chosen hook contraction.

## Hook contraction

The angular word matrix has size 16 and rank ten. With the ten-dimensional chiral pairing, the full 160-row contraction has a rank factorization through 100 rows. FACTOR-HOOK-CONTRACTION.py checks the complete Kronecker identity and two independent comparisons with the original pairing. The final matrix product can then be replaced by the scalar contraction that is actually needed. Only structurally zero child coordinates are removed.

For the three Laurent matrices L,C,R, let their entrywise valuation lower bounds be vL,vC,vR and their known absolute precision bounds eL,eC,eR. Their scalar contraction is known below

    min(eL+vC+vR, vL+eC+vR, vL+vC+eR).

The script computes coefficients only below that bound. A nonzero negative coefficient is a certificate of a pole of the selected candidate term. Vanishing of a truncated block is not called absence of a pole unless every negative order is covered.

## Status at 02:22 UTC

Native precision-four and precision-twelve runs are in progress. No variable-geometry hook coefficient is yet claimed. Their eventual status must be read from the final report and any completed BOUNDED-...-HOOK-P*.json receipt. The physical membership and detector quotient remain uncomputed regardless of the outcome of this diagnostic.


## Full projection controls, 02:42 UTC

`LAURENT-PROJECTION-CONTROLS.json` checks the entire pullback/Gram rescaling/Fourier/remapping/factored-contraction path on two previously evaluated physical child tensors (cuts 0 and 10, fixture 18045, Bose line power 2). Multiplying each exact child by a synthetic t^-1 gives a known Laurent coefficient at -1. Both reproduce the independent rational hook read divided by the physical channel mass. The controls introduce the pole by hand and do not prove a variable-geometry pole. `CHECK-LAURENT-PROJECTION.py` regenerates them; the full replay repeats this calculation.

The precision-twelve normalized-feature run was stopped at 02:35 UTC after three of six native covariant pairs and before projection. The precision-four normalized-feature run and a direct-feature precision-four alternative remain active. The latter removes temporary series divisions and passed its own complete 4,900-state constant control in 170.16 seconds.


## Native and integer series, approximately 03:06 UTC

Factoring one Laurent valuation from each feature lets the sector interpolation and Fischer lift run in native FLINT series. Ten varying Laurent fixtures match 10,768 generic-LQ coefficients, and the complete constant frame matches 4,900 state coefficients in 23.49 seconds. A further variant clears all rational denominators before sector interpolation and divides by the common scalar only on the final tensor. Its ten genuinely rational fixtures match 11,210 coefficients; its complete constant frame takes 21.07 seconds. Unresolved zero-series terms retain their precision and their denominator factors. The checkpoint deserializer was corrected to construct fmpq coefficients explicitly; 720 JSON round trips, including unresolved zero jets, now pass.

The compiled precision-four checkpoint is saved. Its conservative projected order range is [-7,-5): orders -7 and -6 can be read if the state reconstruction completes. Vanishing there would not determine later coefficients. This budget is computed from the term and pullback precision bounds, not inferred from zeros. The generic direct-feature run was stopped before producing a child; native and denominator-cleared runs continue from the same exact compiled input.


## Final bounded reconstruction status

The original full Q(t) hook reconstruction failed computationally: one run exhausted a FLINT allocation and the other accumulated very large intermediate rational functions. A bounded exact Laurent rebuild was then implemented, with explicit absolute precision. Controls cover 480 rational arithmetic operations, 102,384 conformal-covariant entries, complete 4,900-state constant tensors, two full synthetic-pole projections, 10,768 native/generic and 11,210 integer/generic varying-series coefficient comparisons, and 720 cache round trips. A compiled variable-geometry checkpoint is retained. The integer-series evaluation completed the variable-geometry child and selected-pair hook projection; its certificate is `INTEGER-BOUNDED-SOURCE-HOOK-RF-HOOK-P4.json`. The first nonzero computed Laurent coefficient is at order -7, giving a pole in this auxiliary selected-pair prescription. These are auxiliary-prescription diagnostics. They neither construct the globally regular a7 and compatible U7 nor give a separator for the full seven-field image or a detector quotient value.
