# Reconstruction ledger (in progress)

Started 2026-11-17 19:33:21 UTC. The seven-field membership problem is not yet decided. No error affecting an audited classical-theorem claim has been found. The public folder is read-only; all rebuilt data live here.

## Actual polar input

The GX physical sextic evaluator was recovered from the 139-column basis recipes and the rational particular. It reproduces all 2,468 nonzero coefficients of the archived frame-428 all-state read. The 21 pair and 35 triple cut contractions on the archived supersymmetric momentum line were recomputed over Q. A second reconstruction exports their full state dependence in factorized form.

For a pair cut, choose rational parent residual Darboux rows R of dimension six and child rows of dimension four. Let h be the linear cubic cofactor and B the linear child quotient map after subtracting one pivot row. For a child exterior index I and a parent index set P of size |I|+1, the pullback coefficient is

    C[I,P] = sum_j (-1)^j h[P_j] det B[P without P_j,I].

This is contraction by h followed by the exterior power of the quotient map. The choice of pivot disappears in the contraction. Apply this map in each of the four species to the complete rational sextic Fock vector. The global scalar is -g^(-6), with an additional g^(-(k_2+k_3)/2) for the two right child occupations. Those occupations have even sum on every supported coefficient. REBUILD-PAIR-TENSORS.py exports the resulting all-state tensor without expanding a 2^24 array.

For a triple cut the cofactor is an alternating two-form H. The corresponding map is

    C[I,P] = sum_(i<j) (-1)^(i+j-1) H[P_i,P_j]
                         det B[P without P_i,P_j,I].

It sends parent exterior degree k+2 to child degree k in a two-dimensional residual space. The child is D5 + pi R4 with the audited two placements. A temporary quadratic spin frame is eliminated by separating its two scalar components, finding an exact Q-basis of their joint pullback image, and expressing the complete four-factor tensor in that product basis. Every coefficient of the second scalar component must vanish. The exported tensor is entirely over Q. This is stronger than testing cancellation in a few state contractions. REBUILD-TRIPLE-TENSORS.py performs this check.

The first extra probes (1,1,1,1), (2,2,2,2), and (3,1,2,2) in SEVEN-POLAR-CUTS.json are zero controls: the physical seven-wave tensor has total residual occupation twelve. They are not evidence for the absence of other physical sectors. The full factorized tensors include the supported occupation patterns, including (5,5,1,1), (4,4,2,2), and (5,3,1,3), as well as the central (3,3,3,3) pattern.

## Attempt at the missing fixed-plane construction

ATTEMPT-FIXED-PLANE-LINES.py reconstructs zero-polynomial-part Ward amplitudes along three different auxiliary lines at the same conserved momentum frame. It keeps four supported state patterns. This is an attempt to turn the recovered polar input into the fixed-six-plane amplitude required by the single-Gram certificate. Any disagreement is a boundary/contact ambiguity; without a global polynomiality check it is neither a negative seven-field witness nor proof that the difference is a local contact.

The archive's fixed-six-plane and single-Gram certificates are existence proofs. The desired F20 must be regular on the fixed-plane shell away from the prescribed physical channels, and Delta(T-F20) must be returned in the generated Euler quotient. A chosen one-variable partial-fraction section does not automatically have these properties. Conversely, the lack of a serialized F20 is not a new physical free parameter: admissible choices differ by the homogeneous contact image. The missing object is an effective regular construction and a common coefficient/jet presentation.

## Lower choices

REBUILD-SEXTIC-KERNEL.py recomputes all determining GX Gram rows over Q, retains all 139 contact columns, and returns the eight-dimensional homogeneous kernel with exact multiplication back. Modular computations select pivots and cross-check conventions only. HOMOGENEOUS-READS.py measures an eight-dimensional physical image and computes all 21 cubic polar attachments. CHECK-SEXTIC-PARITY.py finds the identity parity matrix, retaining all eight directions. The latter are not called U7: that name is reserved for their image after the same regular fixed-plane construction and Gram-jet map as the source.

LOWER-CHOICES.md retains the coupled lower filtration. In particular, the two nonzero quartic candidate seeds K4(s^2+t^2+u^2)^3 and K4(stu)^2 have not been proved normalizable away. Their compatible continuations must remain in the full L6 problem.

## Other checks

TORSION-CHECK.md checks Delta injectivity under the retained generated Euler comparison. This is an ordinary coefficient-module statement, not a Ward/BV return certificate. The classical core replay reached its successful mathematical conclusion (all 430 annihilations); its process then encountered a Windows scratch-directory cleanup lock. That cleanup error does not change any checked identity and is not a theorem error.


## Marked-chart regularization and a common enlarged test

The exact marked-minor chart is Ward-closed off cut and passes two full rational sextic sewing controls. Its nonzero double-volume principal part is now reconstructed as an explicit polynomial formula on the common five-plane. The identity K6_ij=s_ij Kred_ij was checked on all 21 channels. MARKED-REGULARIZATION-JETS.json also records the first normal derivative, computed without physical mass division in the polynomial formula and checked against direct differentiation on one channel.

MARKED-REGULARIZATION.md distinguishes the missing six-plane weight-32 regularizing contact from the eleven-dimensional contact in CHI9 (13). ENLARGED-JET-TEST.md gives a linear system retaining this regularizing contact as an unknown, so one need not freeze a particular regular lift before testing the later forbidden jets. The hook and square common-curve five-jet computations are complete, and the 418-column leading quotient has a fresh nonzero minor modulo 1009. Neither supplies an inhomogeneous a7 or a complete U7 until the full common coefficient presentation is built.

## Explicit polynomial endpoint corrections

The archived mixed-endpoint and same-leg alternating correction has been ported to exact polynomial determinants and contracted against the actual square chart. A stronger same-leg replacement cancelled the leading kernel only in an aligned five-plane spin frame. An independent-normal check exposed its missing independent left/right little-group covariance. That candidate was withdrawn and its continuations stopped; the exact covariance rejection is retained. The archived mixed/alternating correction is unaffected. The exact square child formulas now include all eight homogeneous sextic variations, so their leading regularization and normal jets can be computed in the same presentation. See the individual correction scripts and their completed per-channel caches; the final aggregate certificates are emitted only after every channel passes.


## Complete sextic representation and lower marked charts (six-hour checkpoint)

The physical sextic image has dimension 106. The outer/primitive/square projections see only 51 dimensions; their kernel is the 55-dimensional Sp(4) type (4,4). A central null-cone probe presentation now supplies the missing coordinates and a complete rational inverse. The 19 raw level-four contact columns plus the explicit physical exchange sum reproduce all 55 central probes for the particular and eight homogeneous changes on two frames (990 exact comparisons). See CENTRAL-PRESENTATION.md.

Both 28-column hook and square polynomial presentations now retain all eight lower choices. The outer 13-column marked chart has also been constructed. All nine columns on each of two cuts in all three charts agree with independent physical sewings. The square and outer five-coefficient calculations are complete; the hook calculation is running. The outer source and admissible partial contact pass separate left/right frame shears and Ward shifts for every basis row.

The full rational-function hook attempt did not produce an amplitude: the physical evaluator failed a FLINT allocation, while the auxiliary evaluator accumulated very large rational functions before serialization. The task-owned auxiliary process was stopped, the empty incomplete cache was renamed, and the failure is explicitly recorded. No missing output is treated as a vanishing certificate.

A public-tree hash comparison detected concurrent additions and edits outside this task. The used order-three paper, code and seven-field provenance inputs were unchanged. Initial and subsequent snapshots and differences are preserved; no blanket whole-tree unchanged assertion is made. Our rebuild runner blocks writes outside chi9-seven.


The independent covariance checks are complete for every row of the 28-term hook and square polynomial bases and their valid partial contacts. The stronger candidate was also tested after full Bose summation: both independent chiral shears have nonzero summed anomalies. This closes the possible loophole that channel anomalies might cancel globally.


## Final-period controls and bounded diagnostic

The common outer/hook/square data are complete: three charts times 21 channels, nine columns and five coefficients. The expanded complete replay passed in 108.21 seconds before the final small additions. The restricted outer remainder test then completed on 16 probes (rank six versus augmented rank seven), with a rational separator only for that partial ansatz. The complete Bose rejection baseline was independently checked on all 21 aligned kernels.

The central 55-dimensional component now has an exact equivariant projector in the 106-dimensional physical representation. All ten full Lie actions commute with it. The full character is 1+1+14+35+55; the central homogeneous contact coefficient block has rank seven. These representation data do not identify any seven-field cohomology dimension.

A bounded Laurent implementation is being tried to recover the failed hook diagnostic. Its explicit precision arithmetic passes 480 exact polynomial cross-multiplication controls; the native conformal-row method passes 102,384 covariant checks; and the physical reference-frame evaluator matches 4,900 supported or zero slots. The hook contraction has an exact rank factorization from 160 to 100 intermediate rows. At 02:29 UTC the variable-geometry coefficient is still uncomputed. See BOUNDED-LAURENT-REBUILD.md and the final status rather than interpreting incomplete caches as zero.

The full input authentication at 02:24 UTC checked 1,035 declared imports and 151 additional exact copies, with no changed originals or private differences. The public tree still has the separately recorded 125 additions and nine modifications; used order-three inputs are unchanged.


### 2026-11-18 02:37 UTC: retain the lower choices in the common principal restriction

The six summed principal reads on the saved common curve have an exact 6-by-8 lower-change matrix of rank six. A rational affine solution and two-dimensional homogeneous kernel multiply back. Thus the fixed-particular principal poles alone cannot reject a globally completed source with variable lower choices. The complete contact space and earlier compatible changes remain uncomputed. The direct-feature Laurent constant control passed all 4,900 states; its variable-geometry precision-four run is active. The much slower precision-twelve normalized-feature run was stopped after three native covariant pairs and before any projected coefficient.


### 2026-11-18 02:51 UTC: native bounded sectors and replay integration

Native fmpq_series sector reconstruction factors each feature valuation into the term coefficients. The full frame-428 body passed all 4,900 state checks in 23.49 seconds, versus 170.16 for generic LQ sectors. Ten varying rational-Laurent sector fixtures pass coefficient-level comparison with the generic implementation. A variable-geometry precision-four native run is active; the old normalized-feature precision-four run was stopped before a child tensor was serialized. The direct-feature generic run remains active for comparison.

Expanded replay integration required the same authenticated archive JSON files under both private data roots because archive modules cache their defining root. All 63 overlapping scripts and 54 overlapping JSON data files were identical; ten private dependencies were copied in total. The full projection replay subsequently passed both mathematical controls; its aggregate comparison needed JSON tuple/list normalization. These are private reproducibility fixes, with no change to the mathematical input or audited theorem.


## Final bounded reconstruction status

The original full Q(t) hook reconstruction failed computationally: one run exhausted a FLINT allocation and the other accumulated very large intermediate rational functions. A bounded exact Laurent rebuild was then implemented, with explicit absolute precision. Controls cover 480 rational arithmetic operations, 102,384 conformal-covariant entries, complete 4,900-state constant tensors, two full synthetic-pole projections, 10,768 native/generic and 11,210 integer/generic varying-series coefficient comparisons, and 720 cache round trips. A compiled variable-geometry checkpoint is retained. The integer-series evaluation completed the variable-geometry child and selected-pair hook projection; its certificate is `INTEGER-BOUNDED-SOURCE-HOOK-RF-HOOK-P4.json`. The first nonzero computed Laurent coefficient is at order -7, giving a pole in this auxiliary selected-pair prescription. These are auxiliary-prescription diagnostics. They neither construct the globally regular a7 and compatible U7 nor give a separator for the full seven-field image or a detector quotient value.
