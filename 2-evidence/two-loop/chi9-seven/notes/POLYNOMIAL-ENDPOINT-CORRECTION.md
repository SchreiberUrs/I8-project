# Polynomial endpoint correction: admissible part and rejected strengthening

The archived mixed-endpoint and same-leg alternating correction is admissible and has been reconstructed over Q. A proposed strengthening that cancelled the whole leading pole in aligned five-plane spin frames is **rejected**: it fails the independent left/right little groups of the six-plane. Its apparently successful leading cancellations and diagonal-frame controls must not be used as a global regularization certificate. No audited classical-theorem claim is affected.

## The admissible polynomial kernel

Write V for the oriented six-volume, s_ij=det[L_i,L_j], and K6=6 V K for the undivided endpoint matrix. Let R_i be the undivided skew adjugate reference and I_i=R_i T_i J^t. These are polynomial matrices. On the pair chart write I_i=L_i B_i+L_j E_i and I_j=L_j B_j+L_i E_j. The reference identity gives E_i=6V(T_i^t L_j)^(-1), and similarly at j. The diagonal blocks of K6 are s_ij B_i and -s_ij B_j; its off-diagonal blocks are multiples of V.

For mixed diagonal entries, replace column a of L_i by column b of I_i and column c of L_j by column d of I_j in det[L_i,L_j], and take the negative determinant. Use its transposed copy for the opposite order. Complementary components enter together, giving O(V^2). Thus this polynomial expression agrees with the mixed part of K6 tensor K6 / s_ij through first normal order, where s_ij is a unit.

For same-leg entries put D_i=det[I_i,L_j] and D_j=det[L_i,I_j]. The admissible alternating correction is

    C_alt,abcd = (D_i/2) J_ac J_bd,

and similarly at j. Here a,c are left little-group indices and b,d are right indices, so the two skew forms pair indices within their respective groups. This removes the alternating part exactly. The symmetric same-leg leading part and the single off-diagonal first-order terms remain.

The marked external vertices are individually Ward closed. Contracting the polynomial kernel against them gives a polynomial Ward contact on the fixed six-plane, of weight 32. Summing all pair channels with the original relabelings preserves permutation covariance. The kernel itself divides by neither physical masses nor the volume. It is a six-plane regularizing contact, distinct from the eleven-dimensional K32 in CHI9 equation (13).

`REBUILD-SQUARE-POLYNOMIAL-CORRECTION.py` computes its actual contraction and the remaining first two coefficients on all 21 pair channels. `SQUARE-POLYNOMIAL-CONTACT-CONTROLS.json` checks finiteness and nonzero value at a physical mass divisor, Ward shifts, and simultaneous diagonal spin-frame shears. `CHECK-INDEPENDENT-LITTLE-GROUP.py` adds the necessary independent left/right checks, which the archived correction passes.

## Why the stronger candidate fails

In aligned five-plane frames one has I_i=L_i(-beta_i J), so D_i=s_ij beta_i^2. The replacement D_i J_ab J_cd therefore cancels the entire same-leg leading kernel on those frames. It also passes simultaneous left/right frame changes. These facts initially suggested a stronger polynomial correction.

They do not establish six-plane covariance. At a six-dimensional massless leg the left and right SL2 frames are independent. J_ab pairs one index from each group and is not invariant under their separate transformations. The exact direct test keeps all momenta fixed, changes one chiral frame and its tester rows, and finds that the source and admissible correction stay fixed while the stronger candidate changes. The failed independent-normal test was the first diagnostic of this defect.

`EXACT-LITTLE-GROUP-PROJECTION.json` proves the structural reason over Q. The six infinitesimal generators on the 16-component rank-four tensor have common kernel dimension one. The invariant projection of J_ab J_cd is exactly (1/2) J_ac J_bd. The discarded tensor is symmetric in a,c and in b,d and has squared coefficient norm 3. Thus projecting the stronger candidate back to admissible constant little-group tensors returns the archived alternating correction, with no extra leading cancellation.

The stopped scripts and their partial caches are retained as rejected-candidate diagnostics. They are excluded from the positive regularization certificates. Their source Taylor coefficients remain valid numerical evaluations, but the candidate contact columns must not be counted in J7, U7, or the local boundary image.

## The remaining reconstruction problem

The original double-volume pole has not been removed. One still needs a globally admissible polynomial Ward contact H32 matching both principal coefficients in all sourced sectors. The same-leg symmetric term requires a momentum-dependent covariant extension; an aligned-frame skew form is insufficient. A common transverse curve supplies exact restrictions of that problem, not its global solution.

The 28-term square child basis now carries all eight homogeneous sextic choices. `REBUILD-SQUARE-LOWER-PARTIAL-TAYLOR.py` keeps those choices and the GX particular in the same common-curve numerator calculation, subtracting only the admissible mixed/alternating contact. Earlier compatible seed changes remain in L6. The complete angular coefficient presentation, a7/J7/U7, and the Ward/BV return are still required.


## Full Bose-sum rejection

The failure is not confined to individual channel terms. `BOSE-CANDIDATE-COVARIANCE-FAILURE.json` applies an independent frame shear at leg zero and sums the changes in all six incident pair channels, separately for left and right chirality. The other fifteen pair terms are individually invariant because their endpoint indices avoid leg zero and all leg-zero spinor columns occur in complete determinant pairs. Both summed differences are nonzero over Q. Thus the full Bose sum does not rescue the stronger candidate. The archived mixed/alternating correction remains valid.


## Retaining the eight sextic choices in this partial construction

`OUTER-RESTRICTED-REMAINDER.json` tests the leading outer remainder after the fixed valid mixed/alternating partial correction on 16 independent tester choices at one exact momentum flag. All eight sextic directions are present. The resulting homogeneous matrix has rank six and its augmentation by the particular column has rank seven. A rational left-null vector and its nonzero source value are stored and multiplied back by the replay.

This separator belongs only to that restricted construction. It does not annihilate the full weight-32 contact image, does not include compatible earlier h4/h5 changes, and has no computed detector quotient image. Its constructive implication is limited and useful: changing the eight sextic coefficients alone cannot make this particular partial correction regular. A more general contact construction is required.
