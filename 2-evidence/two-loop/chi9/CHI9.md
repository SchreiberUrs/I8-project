# The restricted lower restoration for the ten-point detector

> **Erratum (November 2026).** The seven-field size estimates in this report (at most 2,234 forbidden-jet coordinates, at least 762 attainable directions, at most 1,472 remaining conditions) and its use of the single-Gram record (a weight-32 primitive of ΔZ₇) are not proved; see the erratum in ../chi9-seven/CHI9-SEVEN.md. The verdict that the remaining problem is a polynomial lifting and compatibility problem is unaffected.

**Verdict — X4(c): precise obstruction, with size estimates.** The retained Ward machinery does not decide the local, compatible restoration required by the detector. The obstruction is the **polynomial lifting and compatibility problem for the detector's lower Ward observations**, not a missing numerical normalization or the 430-dimensional upper-kernel calculation. Below I specify the observations, their smallest cochain quotient, and the exact membership problems still required. The first available global fallback is the seven-field single-Gram congruence: under the archived extension hypotheses it has at most **2,234 forbidden-jet coordinates**, with at least **762 independently attainable contact directions**, hence at most **1,472 remaining conditions before further reduction**. Its actual source vector and its map to the restricted detector problem have not been computed. Eight and nine fields additionally require compatible lower tails; the nine-field rank-three problem retains three coupled exterior equations. **I have neither proved χ₉^restr=0 nor produced a nonzero CJS witness.** In particular, the known seven-field uncertainty is not itself a witness for the restricted class. The classical core certificate replays successfully; no error in the classical theorem was found.

This is an obstruction report, not a certificate that restoration is impossible. The new exact computations are the boost-window reduction, cut census, collinear CE calculation and mixed-soft inventory. An additional rational replay verifies the archived rank-five map into the six-dimensional `(8,1)` collinear multiplicity space; thus a blanket whole-group vanishing argument is unavailable in that model. Existing geometric and source-comparison theorems are used only in their recorded scopes. No loop integrals or helper agents were used. Public `I8/` was read only.

## 1. Conventions and the three filtrations

Use the category and normalization of Gate A2. Let

\[
 C=C^{\bullet}_{18}/d_H,
 \qquad d=s_0=(S_0,-),\qquad O=(S_1,S_2),\qquad dO=0.
\]

All local ghosts, their reducibility tower, antifields and open-algebra terms are retained. The relative translation/Lorentz sector has zero constant-translation anomaly. The free kinetic complex and asymptotic charges remain fixed. The action-density weight is 20; the first three rigid-ghost coefficient weights are 20, 41/2 and 21.

Three integers must not be identified:

* `m` is the number of external physical waves, including the internal leg when referring to a daughter.
* `v` is total BV valence: each fluctuation, ghost and antifield counts once.
* `N` is the reduced stationary tensor-factor filtration used in GX and the earlier Ward induction.

The total-BV truncation is `Cbar=C/F^11 C`. Its differential is well defined because the classical action has no linear term. In this filtration `d_0` is the quadratic-master-action differential; rigid supersymmetry belongs to an appropriate part of `d_1`, not to `d_0`. The rigid operator `Q` arises **after** the stationary/pair/horizontal comparisons. Nine physical waves plus one rigid ghost have total BV valence ten. A primitive can require valence-ten covariantizing terms, whose ten-point physical contact has no residue.

Gate A2's condition

\[
 \chi_9=0\iff O+dB\in F^{11}C
 \tag{1}
\]

is sufficient. It is stronger than asking only that the observations below vanish. Establishing a weaker condition is not the same as showing that the known reduced nine-leg space is nonempty.

## 2. X1: exactly what the existing proof consumes

The relevant proof is the physical-symbol and residue proof in `symbol.tex`, `sewing.tex` and `component.tex`, supplemented by Gate A/A2 for a ghost-one insertion. Its logical dependencies are as follows.

| Operation | New order-three data required | Already supplied at lower deformation orders |
|---|---|---|
| Bound daughters on generic rays and genuine cut rays | Six negative-charge Ward conditions in the high-weight sectors of complete trees with 3 through 9 physical legs | Complete order-zero, one and two Ward identities |
| Remove poles from the nine-leg weight-20 coefficient | The preceding daughter bounds and physical factorization in that coefficient | Lower-order factorization and the calibrated state pairing |
| Strip six charges at nine legs | Negative-charge closure of the weight-20 coefficient itself | Oriented charge volume and hard-only inverse |
| Put the stripped nine-leg tensor in the joint kernel | Ten bivector-charge equations on that coefficient | The explicit one-leg charge maps |
| Extend the coefficient across longitudinal degenerations | Regular ordinary charts, gauge-independent wave/frame changes, and the polynomial-module extension | The reflexivity and conservation arguments of Appendix A |
| Obtain positivity | The particular ordinary free-gauge decouplings used in the conserving soft test, before the isotropic limit | The form and vector-spinor tester identifications |
| Define the ghost-one ten-point read | Absence of the lower-curvature attachment coefficients that interfere with the constant term and Wess–Zumino charge stripping | Locality, the full tree/BV identity and the relative translation condition |
| Kill restoration ambiguity | The same requirements for the homogeneous difference of two local restorations | `Lambda D J=0` on all 430 upper tensors |

There is **no new order-three restoration requirement at seven legs of order two**. The seven-leg extremal tensor in the surviving five-by-seven source is `T_2`, of degree 14. It is already fixed by the lower solution and the eight-point calibration. The unresolved seven-field *order-three* source has degree 20 and is a different object. Confusing these two is a particularly misleading shortcut.

### 2.1 The high-weight Ward equations can be narrowed

For an even action amplitude define

\[
 c_m=3m-7-\mathbf1_{m\text{ even}}.
\]

The six negative parameters are `N=Lambda^5 L* + Lambda^4 L*`. In the regular shear frame their action is independent of the dual displacement: the extra wedge-two term kills a four- or five-form parameter. Their common contraction kernel has highest weight `3m-7`; integral Laurent powers give the extra unit for even `m`.

Consequently, to prove the ceiling it is enough to impose the six negative-charge identities on the coefficients with `w>c_m`. No rigid Ward equation on a lower-weight coefficient is used in this ceiling argument. At order three, `d=20` and the ray exponent is `l=(20-w)/2`:

| Physical arity | Ceiling | Weights that must be removed | Corresponding ray powers |
|---:|---:|---|---|
| 3 | 2 | 4, 6, 8 | 8, 7, 6 |
| 4 | 4 | 6, 8, 10, 12 | 7, 6, 5, 4 |
| 5 | 8 | 10, 12, 14 | 5, 4, 3 |
| 6 | 10 | 12, 14, 16, 18 | 4, 3, 2, 1 |
| 7 | 14 | 16, 18, 20 | 2, 1, 0 |
| 8 | 16 | 18, 20, 22, 24 | 1, 0, -1, -2 |
| 9 | 20 | 22, 24, 26 | -1, -2, -3 |

At nine legs additionally retain the six negative-charge equations at `w=20` and the ten residual bivector equations on its strip. The first three arities may have zero rows in a correctly transported initialization. They must not be deleted merely by declaring new lower homogeneous contacts to be D-terms: the required global removal and its transported tails are separate assertions in A1/B1 of the ledger.

**Proof of the reduction.** In each forbidden weight, a vector in all six kernels would have weight greater than the maximum of their common kernel, and hence is zero. The charge action is constant along the ray, so no unexamined lower coefficient can cancel this equation. This argument is applied on a generic cut chart as well as an ordinary chart. It concerns the complete amplitude, including contact and exchange terms. At nine-leg weight 20 the common kernel need not vanish; the inverse ordered dual volume gives the top tensor. The ten additional equations then give its jointness.

This is a reduction of the **Ward rows used by the ceiling**, not a construction of a local action realizing them. Nor does it remove the gauge/factorization and insertion conditions in the table.

### 2.2 Soft data and positivity

The only new positive extremal symbol is the nine-leg strip `T_3`. At each labelled leg the relevant low jets are:

* ten linear form-syzygy coordinates;
* five constant vector coordinates;
* twenty-four linear vector coordinates modulo the scalar momentum-line relation.

Thus there are 39 types of low coefficient per leg, with arbitrary polynomial hard data. These are not 39 numerical samples. The ordinary test uses `h_0=sr`, `p_0=x+sr`, and hard-only charge inversion. Every proper mass is kept a unit. The tester is `s` times a free gauge wave plus an `s^2` regular remainder. Its gauge decoupling at the required coefficient removes the linear term. The polynomial extension and conservation argument then give simultaneous membership in

\[
 \overline{\bigotimes_{i=1}^9
 (\mathfrak m_i E_i\oplus\mathfrak m_i^2 O_i)}.
 \tag{2}
\]

The same construction at seven legs establishes positivity of the **already restored order-two** symbol. It is not a proof about the degree-20 seven-field source. Positivity here is a polynomial-jet condition, not an inequality or a reality assumption.

An arbitrary nonjoint tensor cannot be inserted in the centered `D` formula and treated as a physical counterterm. Moving the charged actions to the neutral legs uses the ten Ward equations. Likewise, an arbitrary gauge-broken daughter cannot be substituted into a physical state sum: the longitudinal remainder of a gauge-fixed propagator must first be removed in the projected cut identity.

### 2.3 The surviving cuts

The selected ten-point residue has weight 22. After the daughter bounds, even/even daughters have a strictly smaller summed ceiling. For odd/odd daughters the projected extrema are polynomial in every dual displacement: each simple channel residue has too small a weight, so the cleared numerator is divisible by every distinct channel factor. Their degrees are nonnegative and sum to zero. The only survivors are therefore

\[
 (0,3)\times(3,9),\qquad(1,5)\times(2,7).
 \tag{3}
\]

Here each pair denotes `(deformation order, daughter arity)`. The exact census is 501 unordered cuts and four order assignments per cut: 984 parity exclusions, 765 degree exclusions, 45 cubic–nine survivors and 210 quintic–seven survivors. This is independently enumerated in the new replay.

The eight-leg order-three tree is not a surviving balanced daughter, but its high-weight and gauge identities enter the proof that the nine-leg coefficient has no poles and the exclusion of the ten-point even/even channels. Dropping all eight-leg restoration because it does not appear in (3) would be unjustified.

## 3. A precise minimal quotient — and its uncomputed local presentation

There is a useful exact meaning of “minimal” here: **the smallest cochain quotient retaining the actual lower observations of this proof**. This avoids replacing the problem by the whole truncated BV group. It does not assert that no different proof could use fewer observations.

For a local ghost-one insertion `A`, let `T_0(A)` denote all connected trees with one marked `A` vertex and otherwise classical vertices. Keep the resolved ghosts and sources until the relevant physical projection. Define the linear observation map `E` on `Cbar^1` by the following coefficient reads, with a common generic conserving frame and all label permutations:

1. **Negative-charge rows.** The rigid negative-parameter components of `T_0(A)` corresponding to the input weights in the table, and the nine-leg extremal negative and bivector equations. For `A=O+dB` these are precisely the indicated Ward defects of the complete order-three tree with counterterm `B`.
2. **Gauge rows used in the proof.** The projected free-gauge decouplings in the nine-leg weight-20 pole calculation and ten-leg weight-22 cut calculation; the projected wave/pivot changes used to extend `T_3`; and the constant free-gauge coefficients in the hard-inverted nine-leg conserving soft test. Include the longitudinal/ghost propagator remainders in these identities. These rows are full rational identities on their charts, not evaluations on the centered spectrum. Requiring all lower physical gauge identities through nine is a valid larger implementation; replacing them by these used projections requires actually constructing the projected map.
3. **Insertion/Wess–Zumino rows.** Form the ten-point single-parameter insertion and its two-parameter consistency identity. In these expressions retain the summed contributions containing a curvature vertex of total BV valence at most ten. Extract every nonpositive Laurent coefficient needed to separate the bare ten-wave constant term from lower attachments and to commute the six negative charges through it. Include bosonic-ghost, endpoint and antifield/source terms before projection. Set these attachment sums to zero. They are determined by lower curvature; a ten-physical-wave, one-ghost contact has valence eleven and is not included in `E`.

This is an operator definition. It specifies a finite linear map: at fixed weight and BV valence there are finitely many polynomial jets and finitely many attachment trees. Common denominators can be cleared to form coefficient matrices. Clearing denominators defines rows of `E`; it does **not** license a nonlocal counterterm or division in the local coefficient module. No claimed basis of the independent rows of `E` is supplied by the 262 detector evaluations.

For this observation family set

\[
 \boxed{\chi_E=[E\pi_{10}O]\ \in\
 \operatorname{im}E/E\bar d\,\bar C^0.}
 \tag{4}
\]

This is the proof-relative definition of `χ₉^restr` used here: `χ₉^restr=χ_E`. It is minimal for retaining this specified proof-observation family. I do not claim an absolute weakest condition among different possible descent proofs, or a computed independent presentation of this quotient.

In particular

\[
 \chi_E=0\iff\exists\text{ local }B:
 E\pi_{10}(O+dB)=0.
 \tag{5}
\]

**Minimal-quotient lemma.** Put `K^1=ker E`, `K^0=ker(E d)` and `K^g=Cbar^g` for the other degrees. This is a subcomplex: the only nonautomatic inclusion is exactly the definition of `K^0`, and `d^2=0` handles degree −1. It is the largest subcomplex whose degree-one part is invisible to `E`. Thus `Cbar/K` is the smallest quotient through which all these observations factor, and

\[
 H^1(\bar C/K)=\operatorname{im}E/E\bar d\bar C^0.
\]

Every cochain quotient preserving these observations factors through this one. Formula (4) also removes redundant observations automatically at the quotient level; it does not require guessing which printed rows are independent.

**Sufficiency within the retained tree category.** If (5) holds, the high-weight Ward rows give the ceilings; the gauge rows give the physical cut identities, regular strip and soft jets; the extremal rows put the nine-leg coefficient in `J`. The residue argument therefore gives only the two terms (3). The insertion rows remove the lower-curvature terms that would otherwise spoil the Laurent constant and Wess–Zumino stripping. For two restorations their difference is `dB'` with `E dB'=0`. Applying the same argument to the homogeneous counterterm tree gives

\[
 \Lambda\mathfrak R(dB')=\Lambda D T_{B'}=0.
 \tag{6}
\]

For the classical curvature the mixed term is the fixed `P`; the upper term is killed. Thus (5), with the stated resolved observation map, suffices for the conditional Gate A2 test. A cancellation transfers (5) from `O` to the anomaly by linearity, since `A_2+beta^3 O=dB`. In Gate A2 units the resulting necessary equation is

\[
 q_2=\frac{\pi^6\ell_P^{18}}{442368}\,
 \Lambda(P_{\rm unit}).
 \tag{7}
\]

**What X1 does not establish.** The operator-level quotient (4) is precise, but its local polynomial coefficient presentation, its independent row space and its physical source column are not constructed in the retained packets or here. In particular, it is not established that item 3 follows from item 1 alone, that the gauge rows can be deleted, or that the seven-field supported class is invisible after its higher attachments. Calling just the nine-leg joint-kernel equation “χ₉^restr” would omit these obligations. The remaining minimum is the rank/kernel problem for the map just specified; I do not claim that the 430-dimensional reduced space is that minimum.

## 4. X3: Ward/BV comparison — proved free step and missing filtered step

### 4.1 The free associated-graded comparison

The ledger's Ward-comparison statement is stronger than a generic-momentum comparison. Under its actual classical KT, parameter-pair and generated-jet inputs, it gives a global polynomial comparison including soft momenta and the origin.

At order three put stationary weight `w=9`. With `p` horizontal forms and `g` raw supersymmetry parameters, the coefficient weight is

\[
 9+p+g/2,
\]

and the horizontal total weight is `9+g/2>0`. The imported positive-weight horizontal theorem leaves only the `p=11` row. Its coefficient weight is `20+g/2`. The possible four- and five-wave coefficient discrepancies have weights at most `2m` in the kernel and `2m−1` in the cokernel. At six waves the cokernel bound is 11; at seven or more waves the coefficient comparison is unrestricted. All relevant weights exceed these bounds, including `g=0`.

The sole remaining row has differential `Q`. Flat torsion lowers horizontal degree and cannot connect two surviving rows. The filtration is finite in each total degree. Hence, with the cited classical inputs,

\[
 H^{11}_{\rm free,stat}(m,9)\simeq H^0_Q(M_m;20),
 \qquad
 H^{12}_{\rm free,stat}(m,9)\simeq H^1_Q(M_m;20)
 \tag{8}
\]

for `m>=4`. This is the single-row spectral-sequence argument, not a claim that either group vanishes. The finite filtered-complex principle is described in [Stacks, §12.24](https://stacks.math.columbia.edu/tag/012K). The original local BRST framework includes antifields; its general methods do not constitute an 11D anomaly classification ([Barnich–Brandt–Henneaux](https://arxiv.org/abs/hep-th/0002245)).

### 4.2 Identifying the actual source

Tree BV elimination is valid before the master equation is imposed. In a genuine BV contractible splitting, solve `S_y=0` on the gauge-fixing Lagrangian `y*=0`. The chain-rule terms involving `dy_cl/dx` are multiplied by `S_y`, and the removed internal bracket terms have the same factor. Thus

\[
 \tfrac12(S_{\rm eff},S_{\rm eff})
 =\left.\tfrac12(S,S)\right|_{y=y_{\rm cl},\,y^*=0}.
 \tag{9}
\]

At the first unrepaired external slot this gives the bare curvature read. Otherwise it gives the **dressed** curvature, with all lower insertions. The Nov 10 015017Z note proves this distinction; the Nov 8 041457Z source comparison uses the selected GX primitive and its transported characteristic tails to make the seven-field use legitimate.

Equation (8) does not identify an arbitrary rational tree with the polynomial class in (8). The map in (9), the generated-module continuation and the same lower choices are required. Generic equality cannot detect a supported class. A primitive in a localized Ward module need not lift to a local polynomial BV primitive.

### 4.3 The exact missing comparison for the restriction

To use Ward vanishing to decide (4), one needs a filtered comparison carrying:

1. the actual source, including the chosen lower primitives and their full interacting images;
2. the gauge, soft and insertion observations defining `E`;
3. the **image of local ghost-zero BV counterterms**, not all rational or reduced Ward primitives;
4. the stationary-factor/extended-amplitude filtration to the total-BV cutoff required in (5).

A sufficient formal certificate is a filtered chain comparison to a Ward model with its transferred higher differential, compatible with the observation quotient, whose mapping cone has zero degree-zero and degree-one cohomology in the finite range used. The cone condition ensures both reflection of degree-one exactness and the required lifting of homogeneous choices. An associated-graded group isomorphism with only `Q` does not supply those transferred maps.

Equivalently, after bases are constructed, the missing assertion is the equality of the relevant local-boundary image with the polynomial Ward-boundary image **after the observation map and all lower attachments**. This equality is not among the 430 annihilations, the GX certificate, or the seven-leg order-two reconstruction.

This is the precise comparison obstruction for X3. It is not necessary to prove surjectivity onto every reduced nine-leg tensor; that would be stronger than needed. It is necessary to control the local image for the particular restoration equations. Conversely, no failure of such surjectivity has been proved here.

## 5. X2: what the Ward support theorem actually leaves

For the actual conserved generated module `M_m`, the determinant-primitive identity kills `H^1_Q` after localization at a nonzero maximal pairing minor. Thus its support lies on totally isotropic momentum tuples. Under the depth comparison for `m>=7`, the exact gluing group is

\[
 H^1_Q(M_m)\simeq H^2_Z(K_m),
 \qquad K_m=\ker(Q:M_m\to M_m\otimes S^*),
 \tag{10}
\]

where `Z` is the totally isotropic locus. The depth estimate concerns `M_m`, not the kernel `K_m`; it does not make the right side zero. A source is represented by differences of minor-divided local primitives on overlaps. This theorem is a concrete global obstruction, rather than a reason to ignore the origin.

The current seven-to-nine-field inventory is:

| Stratum | Seven fields, order three | Eight fields, order three | Nine fields, order three |
|---|---|---|---|
| Nonisotropic hard span | Excluded by the determinant primitive | Same | Same |
| Nonsoft isotropic rank 5 | No candidate at this arity | No candidate | No candidate |
| Nonsoft rank 4 | No new candidate | No new candidate | No new candidate |
| Nonsoft rank 3 | Actual source covered | No new nonsoft scalar candidate | Four-equation regular problem; first equation solvable |
| Nonsoft rank 2 | Actual initialized source covered | Pure projective degree 4 remains | Pure degree 2 and distinct bulk degree 7 remain |
| Nonsoft rank 1 | Formal `(q,j)=(6,9),(7,12)` remain | Formal `(4,6)` and an overlap candidate remain | Formal `(2,3)` and an overlap candidate remain |
| Mixed soft, hard rank 3–5 | The four allowed rows below | Additional allowed rows | Additional allowed rows, including rank 5 |
| Mixed soft, hard rank 1–2 | Open | Open | Open |
| All-zero origin | Global polynomial membership, not a point evaluation | Same | Same |

“No candidate” is within the archived geometric comparison. “Remains” denotes a possible target, not a nonzero group or a nonzero source. The eight- and nine-field actual residuals are only defined after compatible preceding choices, unless all lower-curvature attachments are explicitly retained.

### 5.1 Exact collinear recheck

The new replay computes the 1,024-dimensional exterior CE complex with four generators `a_i` and six `z_ij`, `d z_ij=a_i wedge a_j`, over `Q`. It verifies `d^2=0`, all weight-block ranks, and the character selections used in the collinear window. Its total cohomology dimension is 420. The order-three formal rows are exactly those in the table. The overlap rows, in the notation `(q,j,p,s,multiplicity)`, are

\[
 m=8:(9,15,0,1,1),\qquad
 m=9:(6,9,0,3,1).
\]

These finite CE results do not evaluate the physical hook-cup maps, the hard-ratio dependence, or the restriction maps in the complete collinear problem. At seven fields the six-equal `(8,1)` read is zero, but the generic labelled hook has dimension 836 and the five-plus-two invariant fibre has dimension one. The archived partial Fourier contractions cover neither all source terms nor all ratios. I did not promote their one-prime zero checks to exact source vanishings.

**A nonzero universal collinear target, with an exact small certificate.** The Nov 8 20:27/20:35 records isolate the undressed `(8,1)` type. Their complete source and target multiplicities are 12 and 6. I copied the portable input unchanged into `SEVEN-HOOK-INPUT.json` and independently recomputed, over `Q`, the source-basis determinant `4245696000`, target-basis determinant `−1658880`, and five-square hook minor `25719120000`. The full 6-by-12 hook matrix has rank five and is annihilated by

\[
 \ell=(44,84,44,-112,-55,28).
 \tag{12a}
\]

The six coordinates, as `(residual Fock mask, horizontal CE mask)`, are `(4319,903)`, `(207,910)`, `(255,909)`, `(255,910)`, `(639,910)`, `(4319,910)`. The covector is nonzero on the true target basis. With the archived completeness and local comparison, this leaves one copy of the 836-dimensional flavour type in universal nonsoft collinear Ward `H^1`.

This is **not X4(b)**. The missing scalar is `ell(z_7)` for the *fully transferred actual source*, with its residual subtractions, hard-ratio dependence and permissible lower-choice changes. It is not a contraction of six arbitrary raw amplitude values. To use it for the restricted problem one must additionally compute its image under the higher-attachment observation map. This exact target certificate rules out a source-independent claim that every seven-field Ward cocycle is exact, while leaving both physical alternatives open.

### 5.2 Exact mixed-soft inventory

Let `k` be the number of zero legs, `h=m−k` the number of hard legs, `R` their isotropic rank, `b` the number of pure vertex factors, and `b_4` the number of fourth-exterior constituents. The necessary weight condition is

\[
 30-3m-b-b_4=3i-e_i,
 \quad 0\le b_4\le b\le k,\quad h\ge R+1.
 \tag{11}
\]

For ranks `5,4,3`, the possible right sides are respectively `{0}`, `{0,2}`, `{0,2,3,5}`, indexed by projective degree `i` in that order. The distinct allowed `b+b_4` values are:

| m | R=5 | R=4 | R=3 |
|---:|---|---|---|
| 7 | none | none | 4, 6 |
| 8 | none | 4, 6 | 1, 3, 4, 6 |
| 9 | 3 | 1, 3 | 0, 1, 3 |

At seven fields the full list is `k=2: (b,b_4,i)=(2,2,3)` and `k=3: (2,2,3),(3,1,3),(3,3,2)`, all at hard rank three. The JSON receipt gives every row at eight and nine, with the number of labelled zero subsets. Rank-one and rank-two soft cases are explicitly marked unknown rather than omitted.

There are genuine affine soft factors: the earlier one-leg calculation has 15 pure vertex classes and 29 impure vertex classes supported at zero momentum. Deleting a soft leg or evaluating only its residue fibre loses these factors and normal jets. No such deletion is used here.

### 5.3 The origin does not disappear

For a homogeneous class `z`, exactness in the origin stalk means `s z=Qy` with `s(0)!=0`. Extracting the matching homogeneous degree gives `s(0)z=Qy_matching`; thus it gives a global polynomial primitive. A value of `z` at zero momentum is much weaker.

The replay includes the elementary exact control `Q:Q[x] -> Q[x]`, `Q(b)=x^2 b`, `z=x`. Here `z` vanishes in the residue fibre, is zero after inverting `x`, and `x z=Q(1)`, but `z` is not a polynomial boundary. This is a counterexample to a method of inference, **not** a CJS witness.

## 6. The first concrete global membership problem

Freeze the audited lower branch and the particular GX fill for this paragraph. The six-field certificate gives a polynomial Ward primitive under G1/G2. The seven-field comparison then defines the actual `Z_7`. The single-Gram record supplies a weight-32 primitive satisfying

\[
 QA_{32}=\Delta Z_7,\qquad \operatorname{wt}\Delta=12.
 \tag{12}
\]

The record explicitly calls this an existence certificate, not a serialized coefficient vector. Let `K_32=ker Q` and assume the stated injectivity of multiplication by `Delta` on the generated coefficient module. Then the undressed problem is exactly

\[
 [A_{32}]\in\operatorname{im}
 (K_{32}\longrightarrow M_{32}/\Delta M_{20}).
 \tag{13}
\]

Indeed, if `A_32-H=Delta Y` with `QH=0`, then cancellation of `Delta` in (12) gives `QY=Z_7`. Conversely such a `Y` gives `H=A_32-Delta Y`. Without the injectivity hypothesis, a residual torsion cocycle must also be tested; ordinary scalar coprimality is not a substitute.

An unreduced exact block system is

\[
 \begin{pmatrix}Q_{32}&0\\1&\Delta\end{pmatrix}
 \binom{H}{Y}=\binom{0}{A_{32}}.
 \tag{14}
\]

The particular six-plane-divisible presentation reduces it to a forbidden-jet map `J_7`. Its leading angular-two bounds are `184,941,1106`; the two higher jets contribute `2,1`. Hence the target has at most 2,234 coordinates. The eligible contact quotient has at least 762 directions and at most 2,234; the absolute eligible contact space has upper bound 3,186. These are the scoped geometric bounds of Step 3, not new differential ranks.

**Why this does not already decide χ₉^restr.** Full vanishing of (13), with a compatible local lift and subsequent fills, is one route. It might be stronger than the detector needs. To avoid it, one must compute the induced map from this extension defect, with all lower-choice tails, to the observation quotient (4), and prove that its actual image vanishes or exhibit its nonzero value. No such map is given by evaluating `Z_7` on generic rank-five momenta: its remaining support is precisely outside that open set.

Thus the exact missing object is not merely “some seven-point calculation.” It is either:

* the actual source jet `a_7` and the complete matrix `J_7`, together with the compatible lift; or
* a detector-observation map on the relevant extension quotient and its local-boundary image, proving that the unfilled part is harmless through nine legs.

The absence of the first does not prove the second impossible.

## 7. Compatibility, eight fields and the nine-field equations

Writing the stationary filtered differential as `D=D_f+sum_{r>0}D_r`, a true first residual obeys

\[
 D_f b_N=-\left(Z_N+\sum_{r>0}D_r b_{N-r}\right).
 \tag{15}
\]

Every chosen fill must be propagated by its **full** `D` image. Changing a lower fill by a `D_f`-closed term changes later right sides. A nonzero later class for one frozen fill is not a witness against all restorations. The replay includes a two-stage exact linear example with `d b_6=z_6+z_7` and `d h_6=z_7`: freezing `b_6` produces an apparent next obstruction, while `b_6-h_6` solves the full equation. This is only a compatibility control.

For a genuine negative result the remaining system must retain the lower homogeneous choices. In a finite presentation it has the form

\[
 J_7u+U_7h=a_7,
\]

followed by the eight- and nine-field equations with the same `h,u` and their transported tails. At a minimum `h` includes the allowed homogeneous sextic changes; earlier seed changes may be omitted only after their admissible normalization is proved. A fixed-GX negative test alone would not establish X4(b).

At eight fields the pure rank-two degree-four contribution, mixed strata in (11), collinear overlap and origin still require source-specific tests. The eight-field source must include the chosen seven-field correction, its characteristic terms, and the nested three-quartic contribution. A list of lower residues is not that regular polynomial source.

At nine fields there is a particularly explicit local obstruction. In the archived generic rank-three regular model, write the signed zeroth moment as `L_0`, with exterior pieces `ell_1,...,ell_4`. Let `U` and `F` be the commuting exterior operators of that model and write its scalar coefficient as `zeta`, so `B=U+zeta F`. The joint regular membership equations are

\[
 \begin{aligned}
 \ell_1&=Ua,\\
 \ell_2&=\zeta Fa+U^2b,\\
 \ell_3&=2\zeta UFb+U^3c,\\
 \ell_4&=\zeta^2F^2b+3\zeta U^2Fc+U^4d.
 \end{aligned}
 \tag{16}
\]

All unknowns are regular sections of the same `M_0`; no auxiliary or physical mass is inverted. The existing first-gradient theorem solves the first line for the actual compatible source. The next test is

\[
 \ell_2-\zeta Fa\in U^2M_0+\zeta F(\ker U),
 \tag{17}
\]

and the last two lines retain the choices made in solving it. No value of the complete `L_0` after the needed seven/eight fills is serialized in the inputs inspected here. The completed-ring result is also not a global polynomial primitive. The lower-rank and mixed-soft rows remain even if (16) is solved.

If only restricted restoration is attempted, a remaining invisible lower residual cannot simply be called zero in (15). Its descendants must be retained in the observation equations. This is why the restricted problem is a coupled filtered matrix, not three independent tests of `H^1_Q` at arities seven, eight and nine.

## 8. Size and a concrete completion criterion

The decisive restricted matrix is

\[
 M_E=E\bar d:\bar C^0\to\operatorname{im}E,
 \qquad o_E=E\pi_{10}O.
\]

With local relations, integration by parts and covariance implemented in these spaces,

\[
 \boxed{\chi_E=0\iff
 \operatorname{rank}_{\mathbb Q}M_E
 =\operatorname{rank}_{\mathbb Q}[M_E\mid o_E].}
 \tag{18}
\]

A negative certificate is a rational left-null vector for the **complete local image** with nonzero source value. A positive one is a rational local coefficient solution, multiplied back before projection and with the required Ward/BV return checked. This is a smaller, specified target than Gate A2's full `M_9`, but its actual rank is not known.

| Computation | Defensible size statement | What it does not count |
|---|---|---|
| Seven-field Gram-extension fallback | At most 2,234 forbidden-jet rows; at least 762 attainable directions; at most 1,472 remaining conditions under the cited hypotheses | The actual source assembly, local return, lower-choice maps and later equations |
| A dense 2,234-square table | 4,990,756 entries; 39,926,048 bytes at 8 bytes/entry; 159,704,192 or 319,408,384 bytes at 32 or 64 bytes/entry | Rational coefficient growth, Python/object overhead and elimination fill-in |
| Collinear CE selection | 1,024 exterior cochains; exact rational ranks are cheap | The large normal-polynomial/Clifford source modules and physical transfer maps |
| Seven-field generic hook diagnostic | Exact 6-by-12 multiplicity map of rank five; one surviving copy of the 836-dimensional hook; one invariant on the five-plus-two fibre | The actual fully transferred source, its lower-choice freedom, and its restricted image |
| Nine-leg reduced admissible upper tensors | 430 dimensions, already certified | Local BV lifts or anomaly restoration coefficients |

For a transparent unreduced ceiling, use 66 metric, 165 three-form and 352 vector-spinor components, eliminate one momentum by conservation, and ignore gauge, mass-shell, Spin and Bose reductions. In rigid ghost degree `g`, a raw polarized coefficient spanning bound at density weight `W` is

\[
 U_{m,g}(W)=\binom{31+g}{g}
 \sum_{\substack{0\le f\le m\\ f\equiv g\ (2)}}
 \binom mf\,231^{m-f}352^f
 \binom{11(m-1)+W+(g-f)/2-1}{W+(g-f)/2}.
 \tag{19}
\]

Terms with negative derivative degree are omitted. This is not a basis count and does not count the full antifield sector. It bounds the physical coefficient presentation before the essential reductions. At `W=20`, the exact values in the receipt have respectively the following numbers of decimal digits:

| m | `U_m,0` | `U_m,1` | `U_m,2` |
|---:|---:|---:|---:|
| 7 | 38 | 39 | 41 |
| 8 | 41 | 43 | 45 |
| 9 | 45 | 47 | 48 |

These upper bounds are **not lower bounds on the needed work**. They show why a raw all-component allocation supplies no useful runtime estimate. The determinant-primitive alternative at eight/nine fields uses a weight-32 annihilator and a weight-52 primitive, making this raw bound larger still; its exact counts are also in the receipt.

Even the narrowed high-weight fibres are large before invariants. The one-leg physical character is

\[
 8t^3(1+t^{-2})(1+t^{-1})^4.
\]

The forbidden even-parity fibres at seven, eight and nine legs have dimensions 131,386,572,800; 10,471,306,428,416; and 30,202,210,025,472. These are raw fibre counts, not Ward-module or polynomial dimensions. The small 430 appears only after global jointness, positivity, covariance and grading are imposed.

There is no defensible total machine-time estimate for (18) without constructing the reduced maps. The seven-field compression is workstation-scale as a matrix-storage problem; reconstructing `a_7`, transporting local primitives, and building the eight/nine observation maps are the outstanding research tasks. I have not converted an unbenchmarked source-construction problem into a claimed number of CPU hours.

## 9. Replay, provenance and handoff

Run the new checks with the bundled Python, assertions enabled:

```powershell
& '<home>\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' -X utf8 -B `
  '<workspace>/two-loop\chi9\REPLAY-CHI9.py' `
  --output '<workspace>/two-loop\chi9\EXACT-RECEIPT.json'
```

Only integers and `fractions.Fraction` are used. The receipt separates proved finite arithmetic from imported geometric hypotheses and unevaluated physical classes. It includes all mixed rows, not just the abbreviated table. It also authenticates and verifies `SEVEN-HOOK-INPUT.json` (SHA-256 `714f2ee6adcda0c5f86f409d7fab836f60b86b36e3ef904fc84cdda1945c7f54`). The two logical countermodels are explicitly nonphysical.

The public `order-three-code/replay.py core` also passed, using scratch outside `I8/`. Its log is `CLASSICAL-CORE.log`. It verifies all 430 rational annihilations and the signed source SHA-256

`c406634df10698e96a124fabbbd43597836eec2ec05fb922325782b814a839b1`.

This is a replay of the classical core, not a new complete audit. No classical-theorem error was found. No supplied one-prime vanishing was treated as a characteristic-zero source certificate.

Principal local sources, with their scopes retained, are:

* `../TWO-LOOP-STAGE1.md`, `../gateA/GATE-A.md`, `../gateA/GATE-A2.md`.
* Public order-three paper and its matching `component.tex`, `symbol.tex`, `sewing.tex`, `kernel.tex`; `2-evidence/CLAIMS.yaml`; D8/D9 ordinary-transfer records.
* Public provenance `collab/STATUS.md`, `HYPOTHESES.md`, and the requested Nov 15 handoffs through 17:06:22 UTC.
* `I8-allorder/step3-ward-analysis.md`, `step4-ward-and-source.md` and the associated Step 3 receipts.
* `I8r13/research/outputs`: Nov 8 020201Z (GX), 041457Z (actual seven-field source), 163540Z (single-Gram annihilator); Nov 10 015017Z (tree/BV comparison), 015803Z (maximal-minor primitives), 020018Z (contact gluing), 042039Z and 043032Z (rank-three membership and first gradient).
* The Nov 8 202700Z and 203537Z undressed `(8,1)` records and `I8-order3-undressed-81-rational-certificate.json`; the Nov 9 053013Z five-plus-two record. These supply a nonzero universal target, not the physical source value.
* The original Nov 4 continuation files `four-five-point-high-weight-ward-comparison.md`, `free-horizontal-degree-ten-at-higher-multiplicity.md`, and `sixpoint-origin-ward-comparison-at-high-weight.md`.

`INPUT-HASHES.json` records the exact files read for the main derivations. `MANIFEST.json` records deliverable hashes. Handoffs include a strategy reflection. The runtime record states actual elapsed time; the nominal eight-hour budget is not represented as time spent.

The next decisive certificate is a local solution of (18), a complete rational separator for it, or a comparison that reduces it to a fully specified smaller membership problem with its actual source. The existing Gram annihilator, generic-stratum vanishings and reduced upper reference do not supply any of these. This is outcome **(c)**, not a disguised claim of (a) or (b).
