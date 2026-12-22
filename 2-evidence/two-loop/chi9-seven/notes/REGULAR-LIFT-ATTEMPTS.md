# Reconstruction attempts for a regular fixed-six-plane lift

The source polar data have been reconstructed over Q in all 21 pair and 35 triple channels on a conserved physical line. The saved pair and triple tensors support arbitrary external states at those particular cut fixtures. This reconstructs effective physical input, not a global primitive or its forbidden Gram jet.

## Zero polynomial part on a Ward line

For the prescribed simultaneous chiral/antichiral Ward line, take the sum of the transported cut residue divided by its physical channel mass at the base point. This chooses zero polynomial part at infinity. The three-line experiment compares the result for independently chosen auxiliary lines. Auxiliary dependence alone would not disprove the existence of a valid lift: different choices may differ by regular homogeneous contacts.

A stronger test is `ATTEMPT-PHYSICAL-LINE-POLE.py`. First `ATTEMPT-LINE-POLE.py` finds a rational interpolation of two auxiliary choices for which the (0,1) cut slope vanishes, all physical masses are nonzero, and the other 55 slopes and their pairwise cut-root differences are units. Then fix that auxiliary interpolation parameter and vary the conserved physical momenta in a transverse direction. The physical Gram determinant is a unit at the base point. The selected slope now has a simple zero. The exact rational-function read of the supported occupation (5,5,1,1) has Laurent order -6 with a nonzero coefficient. Two separate rational substitutions agree with the independently factored sextic extreme. The full rational function is in `WARD-LINE-NONPHYSICAL-POLE.json`; the earlier auxiliary test is in `WARD-LINE-POLE-ATTEMPT.json`.

At the base point every other cut has a finite distinct root. The regular GX body and the audited five-wave body therefore make those other transported residues regular. The (5,5,1,1) triple residues vanish by the occupation requirement. Consequently the sixth-order pole cannot cancel against another term of this zero-boundary prescription. It is a nonphysical pole of that proposed reconstruction, on the fixed-six-plane physical shell itself. A polynomial contact correction is regular there and cannot cancel it. A boundary term with the corresponding chart singularity is required before the resulting sum could become a regular lift. This is a failure of this reconstruction method; it is not a nonzero seven-field extension class and does not challenge the fixed-six-plane existence theorem.

The reduction to the sextic extreme uses the exact 13-dimensional symmetric degree-six mass-polynomial presentation and the symplectic Hodge map from five residual detector rows to one. `OUTER-CUT-FORMULA.py` verifies the conventions against four complete sewn pair tensors. The polynomial identification additionally uses the archived completeness and regularity argument, with 13 determining evaluations and five holdouts; the holdouts alone are not a proof of global polynomiality.

## Direct off-cut extension

`ATTEMPT-OFF-CUT-OUTER.py` substitutes the same closed formula away from the pair divisor and sums over the 21 pair masses. This is an independent attempt to supply a boundary term. It has the correct factorized outer residue, but the resulting candidate changes under a shift of a detector row by a physical spin row in each of the four flavours. `OFF-CUT-OUTER-ATTEMPT.json` records the exact nonzero differences and the reference-vector test. Thus this uncorrected extension is not a Ward-closed lift. The result concerns this explicit formula only.

Neither experiment supplies a source column a7, a separator, or a detector observation class. The next constructive task is a regular Ward-closed completion, with all homogeneous lower choices retained; numerical cut data must not be substituted for that completion.

## Bose-equivariant line repair

The auxiliary line can be chosen permutation-covariantly: start with f_i = sum_j (q_i.q_j)^k, k = 2 or 3, then project onto the two incidence constraints. Normalizing by sum_i alpha_i preserves this covariance. `WARD-REBUILD-TOOLS.py` implements the construction.

`ATTEMPT-BOSE-LINE-POLE.py` repeats both the auxiliary and physical-family tests with this prescription. `BOSE-LINE-POLE-AUXILIARY.json` and `BOSE-LINE-POLE-PHYSICAL.json` both have exact Laurent order -6 and two independent rational-substitution controls. In the physical-family test all physical channel masses and the five-plane Gram determinant remain units. The other cut slopes and root differences remain units. Thus permutation covariance does not remove the nonphysical pole of the zero-boundary prescription.

The next diagnostic projects the complete sewn tensor onto the angular-two (3,1,0) highest-weight hook, rather than testing an extreme occupation alone. `SOURCE-HOOK-BASIS.json` gives a rational 1040-entry tensor, annihilated by the three positive Sp(6) roots and all six diagonal flavour actions. Its norm is 4800. The Fourier convention and pair pullback have independent exact controls. Work over Q(t) is in progress. Even a nonzero projected pole would reject a candidate formula, not furnish a left-null witness for the membership system.


## End-of-rebuild status of the projected and marked attempts

The complete source-hook diagnostics on power-two and power-three Bose lines give distinct rational values; see SOURCE-HOOK-DIAGNOSTIC.md. The subsequent full Q(t) hook body construction did not finish: one variant exhausted a FLINT allocation and the other grew too large before serialization. SOURCE-HOOK-RF-ATTEMPT-STATUS.json records this failure. No projected hook Laurent coefficient is asserted from that unfinished calculation.

The constructive alternative now has three marked Ward charts (outer, primitive-hook and square), with independent physical sewing controls for the particular and every sextic variation. Their valid mixed/alternating polynomial contacts and common five-coefficient expansions are rebuilt or finishing. The stronger same-leg correction is rejected even after the complete Bose sum, as BOSE-CANDIDATE-COVARIANCE-FAILURE.json certifies. CENTRAL-PRESENTATION.md gives the newly completed physical central child coordinates, while GLOBAL-LIFT-AUDIT.md identifies the additional chain maps needed to turn the archived central existence proof into a coefficient construction.
