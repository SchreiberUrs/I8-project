# Exact rank progress

Updated 2026-11-17 21:44 UTC. This is a working record, not a final verdict.

## Quartic sector completed

The full 26-dimensional F^4 sector of C^(1,6) is spanned by the 26 explicit metric-contraction covariants in certificates/seven-quartic-basis.json. On 24 exact constrained jet fixtures, the domain minor is 2013904582 modulo 2147483629. The linear spinorial derivative has a 26 by 26 minor equal to 2124886972 modulo that prime. Thus the outgoing map in

    0 -> 26 -> 202

is injective over characteristic zero. There is no homogeneous class whose first nonzero field degree is four. The explicit arithmetic bound reported by the contraction engine is 12799321920; even the finite sums and final two-form projection stay well inside signed int64. The tensors and minor row/column lists are saved; scripts/seven_quartic_probe.py replays from the saved basis without repeating the search.

This is stronger than a collection of sampled zeros: nonzero integer minors give genuine lower rank bounds, and the independently computed character bound proves that the domain has dimension exactly 26.

## Lower field degrees still running

The quadratic complex has dimensions 14 -> 17 -> 18. The current target is incoming rank 8 and outgoing rank 9.

The cubic complex has dimensions 31 -> 101 -> 195. The current targets are incoming rank at least 27 and outgoing rank at least 73. Together these would bound the middle cohomology by one; the known standard deformation detects that possible line through its four-point component image after quadratic normalization.

These are target ranks, not results. At this update the cubic incoming search has reached rank 25. The central cubic bosonic F^2 W sector has a complete 11-element basis, and the other central sectors are still being generated. The quadratic search is also active. A full invariant-space basis is required before treating a computed outgoing rank as the desired certificate.

## Conventions verified

scripts/free_tensor_fixtures.py checks gamma-traceless rho, all Weyl symmetries, admissible DF and plane-wave Drho. At the pure spinor it verifies Q^2 rho=0, fixing the relative W and DF terms in Qrho, and Q^2 F=0. The higher-jet fixtures use exact null momenta and integer Spin(6,5) transformations. No inverse momentum, floating-point fit, or division by a physical field is used in the differential or candidate covariants.

## Literature qualification

The separate tr R^4 and (tr R^2)^2 *seven-form Bianchi completions* are obstructed by the lowest-slot calculation. Soueres--Tsimpis (4.17) explicitly associates its conditional action candidates to these Bianchi completions. To discuss arbitrary Weil primitives without that association, use the ordinary component classification and the protected characteristic source read; do not silently identify Weil triviality with the existence of an arbitrary natural superspace law.
