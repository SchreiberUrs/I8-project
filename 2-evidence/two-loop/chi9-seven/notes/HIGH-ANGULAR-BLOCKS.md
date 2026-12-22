# Exact reconstruction of the preliminary high-angular contact blocks

The fresh rational certificates give independent contact blocks of dimensions 258, 126 and 19. They reconstruct the 403-dimensional preliminary correction used in the archived single-Gram existence argument. They are not 403 additional directions in the remaining 2,234-row J7 problem and must not be added to the bound 762.

`SYMMETRIC-CONTACT-BLOCK.json` has rank 258 over Q, with a nonzero 60,239-bit integer determinant. `ALTERNATING-CONTACT-BLOCK.json` has rank 126 over Q, with a nonzero 16,395-bit integer determinant. `SCALAR-CONTACT-BLOCK.json` has rank 19 over Q. Their evaluation frames are genuinely conserved integral five-plane spin frames. `EXACT-FLAGS.py` constructs an integral symplectic residual frame by a unimodular Hermite-kernel calculation and successive unit symplectic pairs. The archive's modular recipes are used only to select columns/pivots and check conventions; the reported ranks are certified by exact nonzero determinants on new integral frames.

`EXACT-ANGULAR-COUPLINGS.json` independently reconstructs the finite physical spin pairings. The two common label-(2,2) couplings are

    [13/32  -9/80]
    [ 1/4   -3/10],       determinant -3/32.

The other high symmetric coupling is 3/8. The trace values are (5/32, 11/64, -63/64), the elementary scalar values are (-15/224, 5/32), and their scalar comparison minor is 5/128. All are rational and nonzero where surjectivity requires it. The chiral invariant bases have dimensions 35, 14 and 30; their pairings and all six generator-invariance identities were checked over Q. The Fourier factor is i^(even)/64, so no floating arithmetic is used.

Together with the archived geometric target dimensions and extension theorem, these blocks supply an effective finite right-inverse calculation for the *homogeneous high-angular correction coefficients*. They do not supply the inhomogeneous high-angular coefficients to which that inverse must be applied. In particular they do not serialize A32, the regular fixed-six-plane lift, or a7.

## The remaining hook image

`HOOK-CONTACT-BLOCK.json` gives rank 204 over Q on nine common physical coefficient functions, with a nonzero 29,167-bit integer determinant. The recipes comprise 152 scalar, 50 epsilon, and two mixed contractions selected from the archived families. The exact reconstruction of 136 additional bridge recipes on four of those functions is completed below. The ranks are combined by the projection-rank inequality, rather than by adding dimensions from incompatible row spaces.

The legacy snapshots used by the bridge calculation have compatible prefixes: all 152 initial scalar columns agree, and the 259 initial columns of the later mass-free table equal the corresponding prefix of the bridge table. This was checked entrywise. No unstated snapshot substitution is used.

## Completed finite common hook certificate

`BRIDGE-CONTACT-BLOCK.json` now has an exact 339-by-339 nonzero integer determinant (45,715 bits), using 203 of the 204 base columns and 136 added bridge columns on four common functions. There are 88 fresh integral flags.

`HOOK-PROJECTION-KERNEL.json` checks the missing base column on every one of those same four-function rows. The full 204-column base has exact rank 203 on that finite common dataset, with a normalized rational relation whose omitted-column coefficient is one. The relation has a nonzero value on an additional function of the exact nine-function block. A column operation therefore gives a triangular 340-by-340 minor equal to the 339 determinant times that nonzero extra read. Unknown bridge entries on the extra row do not affect this determinant. This proves a common hook image of at least 340 over Q, without promoting a sampled modular rank to a global upper bound.

This reconstructs the hook contribution within the archived 761 leading directions. The 418-dimensional quotient and three small trace directions have now been independently reconstructed as described below. The preliminary 403 high corrections remain separate. No new reduction of the bound 1,472 is asserted from adding these numbers again.

## Quotient and small traces rebuilt

`QUOTIENT-CONTACT-MODULAR.json` records a nonzero 418-square minor, equal to 247 modulo 1009, on 112 fresh conserved integral flags. All 418 contact columns use the same four coefficient functions. The common normalization clears the rectangular denominators by 60, which is invertible modulo 1009. The implication is rank at least 418 over Q; no global upper rank follows from this calculation. The evaluator was checked entrywise against the rational calculation on two independent flags (1,672 entries per flag). Every generated integral flag satisfies the exact conservation and individual null conditions; the replay checks these identities and the modular determinant.

`SMALL-TRACE-CONTACT-BLOCK.json` has an exact 129-square nonzero integer determinant of 19,178 bits. The freshly calculated high-spin comparison minor is -5/21504. Subtracting 1/48 and 5/3 times the two comparison columns leaves scalar coupling -1/144 and the label-(1,1) pair (7/128,-1/320). Under the archived 126-dimensional Cartan/trace decomposition these give the three small trace directions. The decomposition is an explicit geometric import; a finite sampled rank is not being used as an upper bound.

Together the reconstructed leading bound is 340+418+3=761. With the already certified nonzero positive-jet direction this recovers the archived lower bound 762. These calculations strengthen the effective certificate for that bound; they do not change 2,234-762=1,472 or construct the complete matrix J7.
