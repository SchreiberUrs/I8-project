# Lower choices and the seven-field affine problem

The reconstructed determining sextic matrix has 1,918 rows, 139 columns and exact rational rank 131. Its eight kernel vectors multiply back to zero, and the GX particular solution multiplies back to the source. The physical images of all eight vectors are independent already on each of three exact frames. The disconnected parity matrix is the identity: all eight directions survive. Under the same archived completeness and Gram-extension hypotheses, these give the full eight-dimensional homogeneous sextic Ward ambiguity. The local stationary return and the interacting seven-field map still have to be implemented. Earlier homogeneous changes must be treated together with their intervening fills, so the full lower-choice block is not automatically just these eight directions. See SEXTIC-HOMOGENEOUS-KERNEL.json, HOMOGENEOUS-SEXTIC-READS.json and SEXTIC-PARITY.json.

In any common filtered chain presentation write D=D0+D1+D2+... . Let b_<7^0 solve the lower equations on the chosen branch. Define the homogeneous lower compatibility space

    L6 = { h_<7 : (D h_<7)_<7 = 0 }.

Its elements include all earlier seed changes together with their necessary fifth- and sixth-field corrections. The seven-field source varies by (D h_<7)_7. Thus the invariant next obstruction is the affine class of R7=(Z+D b_<7^0)_7 modulo D0(C7^0)+(D L6)_7. Once comparison and jet maps are fixed, this is exactly the J7 and U7 system. A sextic change alone lies in ker(D0:C6^0 -> C6^1); its contribution is D1 h6. If h6 changes by D0 g6, then D1 D0 g6=-D0 D1 g6, so its seven-field class is unchanged. This proves that the first lower-choice map factors through the appropriate free cohomology. It does not compute the map.

For earlier choices the conditions are coupled. Starting at arity four, schematically,

    D0 h4 = 0,
    D0 h5 + D1 h4 = 0,
    D0 h6 + D1 h5 + D2 h4 = 0.

The seven-field change is D1 h6+D2 h5+D3 h4. These equations are in one fixed transferred filtration; physical arity, reduced stationary factor number, and total BV valence cannot be silently identified. At total BV level use its actual D0 and retain the full ghosts/antifields. At the Ward level the same pattern requires the transferred higher maps.

## A concrete reason not to delete the earlier seeds

The retained four-particle Ward-line theorem gives K4 f(s,t,u), with s+t+u=0. At density degree 20, K4 has degree eight and f has degree six in the degree-two Mandelstam variables. Its symmetric polynomial space is two-dimensional, with representatives

    f1=(s^2+t^2+u^2)^3,       f2=(stu)^2.

They give rows (216,4) and (2744,36) at (s,t,u)=(1,1,-2) and (1,2,-3). Their determinant is -3200, so neither the Ward identities nor momentum conservation sets this two-dimensional candidate seed space to zero. A canonical redefinition has zero complete on-shell first-vertex amplitude and therefore cannot remove these reads. This does not prove either seed has a compatible nonlinear continuation through six fields. It shows exactly why a separate normalization or extension argument is required before omitting them. The retained A1/B1 ledger explicitly leaves the relevant global D-term completion open.

## What the reconstructed cut columns will supply

For a homogeneous sextic contact, the seven-leg polar variation has a classical cubic attached in each of the 21 pair channels. The lower contact can be evaluated from the exact 139-column five-plane basis after the Gram test and physical parity average. These are genuine columns of a *polar-data map*. Their extension classes would form part of U7 after applying the missing fixed-six-plane completion/Gram-jet map. Identifying these polar columns with U7 itself would skip the central global extension problem. No negative result may use this incomplete block as if it were the entire local boundary image.


## Exact outer image of all eight sextic changes

`HOMOGENEOUS-SEXTIC-POLAR-COLUMNS.json` now contains all 21 cubic attachments for all eight basis vectors, with the full child Fock vectors retained. `HOMOGENEOUS-POLAR-RANK.json` certifies rank eight from 84 supported reads. This is a polar-data rank, not the rank of U7.

`HOMOGENEOUS-OUTER-POLYNOMIALS.json` reconstructs the (4,4,0,0) physical sextic extreme in the same 13-dimensional symmetric degree-six mass basis as the particular GX body. Thirteen determining evaluations and eleven further evaluations agree exactly. The 13-by-8 homogeneous coefficient matrix has rank six; adjoining the particular column gives rank seven. In the archived monomial order the row

    (-3, -1/2, -1/2, -1, -3, 3, 0, 1, 0, 0, 0, 0, 0)

annihilates all eight homogeneous columns and takes value 25/336 on the particular column (in units lambda*c). Thus those eight choices cannot cancel the entire sextic extreme. This is a precise property of the sextic outer-polynomial projection. It does not annihilate the seven-field contact image, does not include compatible earlier seed changes, and is not a seven-field or detector obstruction.

## All eight square-sector polynomial variations

`HOMOGENEOUS-SQUARE-POLYNOMIALS.json` gives a 28-by-9 rational coefficient matrix: eight homogeneous columns followed by the particular GX column. All 168 exact rows agree, with 28 determining rows and 140 holdouts. The homogeneous rank is eight and the augmented rank is nine. The entries have at most 13-digit numerators and 12-digit denominators. Thus the particular is not in the span of the eight homogeneous square polynomials; this is again a sextic projection statement, not a seven-field obstruction.

The complete eligible 67-column comparison has rank 67 modulo the archived prime on 160 of these rows. One cut has a denominator that is zero modulo that prime; its eight rational rows are retained and only its undefined modular comparison is skipped. Under the archived completeness of this eligible square representation, the common determining comparison promotes the fits to polynomial identities. The source terms and all eight lower columns use the same polynomial basis, exact Fock normalization and rational rows.

These formulas allow the subsequent marked square chart and its polynomial endpoint correction to carry all eight sextic choices simultaneously. Compatible earlier seed changes are still retained abstractly in L6.


## Primitive sector, complete sextic body, and common chart jets

`HOMOGENEOUS-PRIMITIVE-POLYNOMIALS.json` reconstructs the 28-by-9 primitive coefficient matrix from 315 exact rows: 28 determining rows and 287 holdouts. Its homogeneous rank is eight and augmented rank nine. The eligible 41-column comparison has rank 41 modulo 1009 on 300 rows with good reduction. The remaining rational rows are retained. As for the square projection, the polynomial interpretation uses the archived eligible-space completeness theorem, not a claim that finite sampling alone proves an arbitrary function identity.

The complete physical sextic representation is now reconstructed, including the 55 coordinates missed by the outer/hook/square projections; see `CENTRAL-PRESENTATION.md`. Every central coordinate keeps the particular and all eight homogeneous columns, with physical exchanges included.

The outer and square marked charts now carry all nine columns through five common transverse coefficients on all 21 pair channels. The corresponding hook computation is also complete. All three use the same parameter scale and volume series; the particular leading and first principal remainders are nonzero in each sector. Each chart matches the full independently sewn physical reads for all nine columns on two rational cuts (54 exact comparisons over the three charts). The admissible mixed/alternating partial contact is propagated in the same coefficient presentation. Nonzero principal remainders are retained. These data are valuable inputs to a simultaneous completion problem, but they are neither U7 nor a test that allows all earlier compatible choices in L6.


## The six common-curve principal equations can be solved

The six summed principal reads (orders zero and one in each of the three charts) on the saved common curve form a 6-by-8 matrix of rank six. All six can be canceled simultaneously by sextic changes: `COMMON-PRINCIPAL-LOWER-RESTRICTION.json` stores a rational solution and a two-dimensional kernel, with multiplication back. This is only a restricted curve test. In particular, the nonzero principal remainders at the fixed GX choice do not prove an obstruction once lower choices are retained.

