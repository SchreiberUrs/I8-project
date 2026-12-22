> **Editorial note (release, 18 November 2026).** Supplementary report by a Codex agent (task: `TASK.md`), preserved as written (re-encoded as UTF-8). It runs the **component** order-three pipeline of the 11D order-three paper on the pure-F⁴ branch of non-abelian 10D super-Yang–Mills, where existence is known. Analogues of the 11D numbers: cyclic upper dimension 2 (11D: 430); marked upper dimension 14 (3813); cyclic attachment rank 2 (230); annihilator dimension 24 (32). No separating functional is found. **Scope:** the projected lower source is identically zero here, by degree counting (§8). The test confirms that the ported pipeline (upper domain, cubic attachment, pole extraction, soft-root step) runs consistently and gives no false positive. It is **not** a nontrivial cancellation of a nonzero source, and it does not close `open-positive-control`. Not independently audited; see claim X-toy-sym-na-component in `../../CLAIMS.yaml`. Release edits: this note was added, and local paths in `inputs.json` were shortened; `SHA256SUMS` was updated for these two files. Replay note: the cold replay (Python 3.13, Linux, run by Claude) regenerates all eight result receipts with JSON content identical to the frozen ones. The replay's final byte-hash comparison fails only because the frozen receipts have Windows line endings. The recomputed values are cyclic upper dimension 2, attachment rank 2, annihilator dimension 24, zero source and no separator.

# TOYSYM-NA-COMPONENT

**Verdict: no separating functional detects an order-three obstruction in the seven/eight-leg component extremal test.** The cyclic seven-leg upper space has dimension **2**; its classical Yang–Mills attachment has rank **2** in a **26**-dimensional eight-leg residue space. The attachment annihilator has dimension **24**, and every annihilator evaluates to zero on the lower source.

**The qualification is essential: the projected lower source is identically zero.** Thus the attachment equation is solved by the zero upper tensor. This is a component check of the upper domain, cubic attachment, transverse-pole extraction and soft-root constraint. It is **not** a nonzero-source cancellation, a proof that the full component obstruction class vanishes, or closure of the 11D paper's outstanding nontrivial off-plane positive control. The result does not use the preceding pure-spinor calculation.

The marked upper space has dimension **14**. The outgoing soft-gluon identity imposes **12** independent constraints, leaving the cyclic space of dimension 2. The marked attachment has rank 14. All arithmetic in the supplied replay is integer, rational, or finite-field arithmetic with an accompanying characteristic-zero upper bound. No numerical tolerances are used.

Status: derived and checked by the producing agent; no independent audit. Work began 2026-11-17 22:39 UTC. No helper agents, no writes to public I8, and no third-party PDFs in this package.

## 1. Problem, colour sector and the comparison being made

Retain the previous task's formal stable-rank single-trace U(N) colour algebra, with
Tr(T^a T^b)=delta^{ab}, no finite-N trace identities, and the U(1) internal state included. Work with one cyclic colour ordering; the other orderings are obtained by relabelling physical waves. This is not a planar approximation to the colour coefficient: a fixed ordered-trace coefficient is computed by its planar channels. Restoring all trace words restores the full single-trace colour tensor.

The coupling beta has relative momentum weight -4, and its first-order seed is the supersymmetric F^4 deformation. The independent alpha'^3 seed is set to zero, as in TOYSYM-NA. The amplitudes at beta order j have normalized momentum degree

    d(m,j) = 4 - m + 4j.

Spinor waves have momentum degree 1/2 in this statement. We assume local, Lorentz-covariant component vertices, ordinary tree factorization through the 8+8 physical SYM states, the free pairing, rigid supersymmetry, and the classical outgoing gauge identity. Lower orders are assumed to satisfy their component identities. No order-three completion, string amplitude or pure-spinor primitive is used as an input.

For the full local problem one would solve

    [Q0,B3] = -[B1,B2]

on the resolved component field/equation/gauge complex. Here we apply the component extremal residue read of the 11D paper to this equation. The resulting finite necessary equation is

    D T = P.

A separating functional means a row ell with ell D=0 and ell P != 0. A nonzero row in the left kernel alone is NOT an obstruction. There are 24 such rows here, and none is a separator.

The dimensions below refer to the stated single-trace sector. Additional independent multi-trace couplings are not counted. Enlarging the order-three upper sector cannot change the conclusion P=0 is in its attachment image.

The public comparison inputs are the order-three paper's symbol, component, sewing, on-shell/root, kernel and evidence sections. Their input hashes are recorded in inputs.json. In particular, the paper reports:

| Quantity | Public 11D calculation | This 10D SYM component calculation |
|---|---:|---:|
| Extremal upper arity | 9 | 7 |
| Residue arity | 10 | 8 |
| Cyclic/global upper dimension | 430 | 2 |
| Marked upper dimension | 3813 | 14 |
| Residue target used | 262 chosen component rows | 26 complete invariant polynomial coordinates |
| Cyclic attachment rank | 230 | 2 |
| Attachment-annihilator dimension in that target | 32 | 24 |
| Marked attachment rank | 262 | 14 |
| Dimension removed by root equality | 3383 | 12 |
| Lower projected source | Nonzero in the published calculation | Identically zero |
| Obstructing separator | Published nonzero pairing | None |

The target conventions differ and are displayed rather than hidden: the 26-dimensional target here is an intrinsic polynomial space, whereas the 11D number 262 counts the selected tests. Their numerical sizes are not expected to match.

## 2. Ordinary component multiplet and the ceiling

Take complexified spacetime V=L direct-sum L*, dim L=5, with
(h+x)^2=2x(h), and fix a volume form Omega in Lambda^5 L*. Every h in L is null. For h != 0 let B_h=L/<h>.

The 16-dimensional physical SYM module can be written

    H_h = Lambda^*(B_h).

At exterior degree k its parity is 1+k modulo 2 and its combined boost/dilation weight is 2-k. Degrees 1 and 3 are the eight vector states; degrees 0, 2 and 4 are the eight gaugino states. This is an ordinary finite-dimensional physical Clifford module, not a pure-spinor superfield. The standard 8+8 on-shell supersymmetry representation is discussed in Caron-Huot–O'Connell, section II.4, equations (15)–(18): [arXiv:1010.5487](https://arxiv.org/html/1010.5487v1#S2.SS4). Our exterior basis and its sewing are constructed explicitly below.

Choose the chirality in which the supersymmetry parameters are Lambda^even L*. The degree-zero parameter acts trivially at h; degree-two parameters give ten positive-weight charges; degree-four parameters give five negative-weight charges. There is no zero-weight charge sector analogous to the ten residual charges on the stripped 11D tensor.

On an ordered m-leg tensor product, put

    V_a = sum_i (-1)^i [e_a]_i,       a=0,...,4,
    Qvol = V_0 wedge ... wedge V_4.

The signs include the odd vacuum on each leg. At least two nonparallel h_i make the five V_a independent, since the intersection of their one-leg kernels <h_i> is zero. The negative charges act by exterior multiplication by these vectors. The positive charges act by contractions whose anticommutators with these five multiplications vanish by sum h_i=0.

Consequently a supersymmetric leading coefficient loses at least five units from the unconstrained weight 2m. Its parity further gives

    c_m = 2m-5             for odd m,
    c_m = 2m-6             for even m.

This is a bound for complete daughter trees as well as contacts. Along p_i=h_i+t b_i, with b_i(h_i)=0 and sum b_i=0, a component of weight w has transverse degree

    l = (d(m,j)-w)/2.

The regular component frame and the local tree representation give only physical simple channel poles. A spin lift of a regular Witt shear can be written 1-2 n wedge b on forms in the convention Gamma(h+b)=i_h+2 b wedge, with n(h)=1 and b(h)=0. It and its inverse are polynomial in b.

For an odd m, every proper cut has daughter arities k+l=m+2 of opposite parity, so

    c_k+c_l = 2m-7 < c_m.

The extremal projected residue vanishes at every generic channel hyperplane. Distinct channel forms are coprime on a generic transverse space; clearing all denominators shows that the entire odd extremal projection is polynomial in ALL transverse directions. This is stronger than homogeneity along one ray and excludes arbitrary rational functions of slope ratios.

At j=3 the balance d(m,3)=c_m occurs at m=7:

    d(7,3)=9=c_7.

The seven-leg extremal coefficient is therefore independent of transverse coordinates. It is Qvol times a unique top tensor. The top one-leg space is a gaugino line. Stripping five charges subtracts 5/2 from momentum degree; testing the seven normalized spinors against their bare polynomial waves adds 7/2. The resulting scalar polynomial has degree

    9 - 5/2 + 7/2 = 10.

There are no further zero-weight Ward equations on this scalar. The positive charges kill Qvol times its top vacuum by conservation.

## 3. Global extension and the correct zero-leg condition

This upper bound is global; it is not the rank of sampled tensors.

After conservation the longitudinal base is L^6. Away from zero legs, vanishing proper sums, collinear pairs and rank loss, choose regular transverse data avoiding the proper masses and strip by a nonzero hard five-charge minor. The result is a regular scalar there. The excluded sets have codimension at least two: a zero leg or proper sum has codimension five, a collinear pair codimension four, and failure of six independent longitudinal variables to span L has codimension two. A scalar regular in codimension one on this affine normal space extends polynomially. Coincidences of channel slopes cause no extra divisor: locally choose transverse data avoiding their values, after the pole-cancellation argument.

The bare tester for the top gaugino line is

    nu_h = i_h Omega.

At a longitudinal zero leg set h=s r and take its full null momentum to be p=x+s r, with x(r)=0. Then

    chi(s)=s i_r Omega,
    (i_(s r)+2 x wedge) chi(s)=0.

The full momentum at s=0 is x, not a soft zero momentum. Other hard waves can recoil regularly so that all full momenta are null and conserve. Strip using hard charges only. The tester has one explicit power of s, and there is no gaugino gauge subtraction. Thus the scalar upper vanishes to order at least ONE at every zero longitudinal leg. The gravitational order-two vanishing condition must not be imported into this SYM problem.

scripts/soft_chart.py supplies a conserving chart at s=0 with all 56 proper seven-point masses nonzero, and a hard-constraint pivot minor -36. Keeping its free dual entries fixed and solving the same pivot block supplies a rational regular family near s=0. scripts/component_controls.py verifies the bare soft-spinor Dirac identity and 800 ordinary exterior Clifford anticommutators.

## 4. Exact upper dimensions: 21 -> 14 -> 2

Write the oriented complementary five-minors of seven conserving momenta as

    Delta_ij = (-1)^(i+j-1) det(h_k : k not in {i,j}) = z_i-z_j,
    z_6=0,                  0 <= i,j <= 6.

These signs use increasing remaining labels. The six z_i for i<6 are algebraically independent: after conservation this is the maximal-minor invariant ring of a 5-by-6 matrix. The first and second fundamental theorems for SL invariants give maximal-minor generators and Pluecker relations; at 5-by-6 there are no relations among these six generators. See Sturmfels, [Algorithmic Invariant Theory, slide 23](https://simons.berkeley.edu/sites/default/files/docs/1888/slidessturmfels.pdf). Thus degree-ten scalar invariants are arbitrary quadrics in six z variables, of dimension 21.

For h_i=0 with i<6, the z-vector lies on the i-th coordinate axis. For h_6=0, all six z_i coincide. The seven zero-leg conditions therefore remove the six square coefficients and impose one relation on the fifteen cross coefficients:

    T = sum_(i<j<6) c_ij z_i z_j,        sum c_ij=0.

This is the 14-dimensional marked upper J_bullet. Simultaneous positivity is attained, not just bounded: the 105 products

    Delta_ij Delta_kl,       i,j,k,l distinct,

span dimension 14. Every such product contains every leg in at least one of its two determinant factors. The replay selects 14 independent products and expresses both cyclic upper basis vectors rationally in them.

Cyclic rotation acts by z_i -> z_(i+1)-z_0. Define

    q_r = sum_(i=0)^6 (z_i-z_(i+r))^2,     r=1,2,3,
    U_1=q_1-q_2,                         U_2=q_1-q_3.

Indices in these formulas are modulo seven. The invariant quadratic space has dimension three before the zero-leg condition. That condition removes their common square part, giving

    J = <U_1,U_2>,             dim J=2.

Equivalently, 1-R has rank 12 on J_bullet. The upper is a complete space satisfying the stated extremal, polynomial, colour and positivity conditions. It is not a claim that each basis vector independently lifts to a full local component deformation.

## 5. Soft root: colour charge replaces gravitational momentum

For an equation-level deformation, root independence must be justified before restricting the marked space. Use the tree with an outgoing longitudinal soft gluon q=tau u. The unprojected classical gauge identity kills the amputated source after proper-subset equations have been solved. Regular terms vanish with the explicit tau in the longitudinal test. Only external-line poles survive.

The ordinary Yang–Mills cubic Ward identity cancels the adjacent external propagator and acts by the adjoint colour generator on the hard state. On gauginos this is the kinetic identity
Gamma(q)=Gamma(k+q)-Gamma(k); on vectors it is the corresponding difference of transverse kinetic operators. Quadratic gauge compatibility removes gauge-state pieces. Positive-weight cubic corrections are absent (the unique supersymmetric three-point Ward line has only the classical momentum degree).

Let A_i be the hard scalar with output at hard leg i, lowered with the free pairing and restored to one graded order. In a fixed trace word, inserting a soft generator at a hard leg through a commutator is the difference of the two adjacent insertion words. Independence of formal trace words gives

    A_i-A_(i+1)=0.

The seven-cycle incidence matrix has rank six. This argument uses colour conservation, not the gravitational equation sum k_i A_i=0; it remains valid when the seven longitudinal momenta span only five dimensions. It yields (1-R)T=0, whose polynomial rank is 12.

The replay constructs the colour incidence matrix and root-defect map. It also checks directly the longitudinal three-gluon identity with q=tau f_0, k=e_0 and transverse hard tests e_1,f_1: the cubic numerator and channel mass both equal 2 tau for tau=1,2,3. The fermionic kinetic identity follows from the explicitly checked ordinary Clifford representation.

For completeness, define the directed map D_+ on all 14 marked tensors: at each adjacent merger keep external label zero as the root, or use the merged leg as root when the merger contains zero. On cyclic tensors it agrees with D below. Its rank is 14 in the raw 196-dimensional residue coordinate space. The combined map

    T -> (D_+ T, (1-R)T)

has rank 14 in a target of dimension 196+12=208. Its full left kernel has dimension 194. The replay supplies all 194 rational rows and verifies them exactly. The combined lower source is also zero.

## 6. Cubic attachment from ordinary physical components

The replay uses all sixteen physical internal states, not a bosonic-only sewing and not an imported cohomology differential.

For a pivot r with h_r != 0, use screen indices j != r and

    P_h(a,j)=delta_aj-delta_ar h_j/h_r.

The coefficient of Qvol on five occupied screen slots is the determinant of their five P-columns, including the leg signs (-1)^i. Let

    omega_h=(-1)^r h_r.

The free pairing of a k-fold screen wedge with its complementary (4-k)-fold wedge at opposite momentum is omega_h times the exterior reordering sign. All tensor-product and external-rotation fermion signs are retained.

At three points, the five creators and seven independent contractions leave a unique component Ward line. Direct substitution into the standard colour-ordered three-gluon vertex gives

    A_3 = 2 Qvol

in these units. scripts/cubic_control.py checks 192 bosonic components (96 nonzero) and obtains this same factor every time. Supersymmetry then fixes the remaining components of this unique line.

For the adjacent pair I={a,a+1}, put H=h_a+h_(a+1). The left three-point daughter has momenta (h_a,h_(a+1),-H); the right seven-point daughter has momenta (H,h_(a+2),...,h_(a+7)). For unit cubic Qvol, the explicit physical-state sum is

    R_I = (-1)^(a+1) Qvol_8 wedge W_I * T(daughter),
    W_I = sum_(i in I) (-1)^i [H]_i.

This exterior identity follows by choosing the parameter basis (H,s_1,...,s_4). The four screen directions are saturated by the inverse kinetic pairing; its omega factor cancels the screen determinant. The common kernel direction H produces the remaining external W_I. All other five exterior directions form Qvol_8. Restoring external graded order gives the displayed sign. This derivation is valid on every pivot chart and hence extends as a rational identity.

For a conserving transverse list b_i with b_i(h_i)=0, the ordinary first transverse Ward contraction is

    C_b = sum_i (-1)^i b_i contraction_i.

The degree-zero spinor parameter is trivial at h. Pulling it back by the regular spin shear produces a degree-two term proportional to n wedge b, whose on-shell contraction i_h is b. Thus C_b is the first transverse ordinary supersymmetry charge, up to one common nonzero Ward unit. It kills Qvol_8. Furthermore,

    C_b W_I = b_I(H) = B_I/2,
    B_I = 2 b_I(H).

After the exterior degree-five sign is included, the unit-cubic read divided by the channel slope is (-1)^a Qvol_8/2. The physical cubic factor 2 therefore gives

    (D T)(h_0,...,h_7)
      = sum_(a=0)^7 (-1)^a
          T(h_a+h_(a+1), h_(a+2), ..., h_(a+7)).

Indices are modulo eight, and the daughter has seven entries. The coefficient is the ordered-trace coefficient of the ordinary commutator cubic. A common nonzero kinetic/coupling unit would rescale D and cannot alter rank or source membership.

This is a necessary residue equation: on a one-parameter regular transverse family the degree-zero parameter begins at t C_b. Acting on a regular eight-leg contact gives order t, while acting on the leading 1/t factorization terms gives order one. An eight-leg contact therefore cannot repair this extracted constant Ward term. In the two-parameter family the same numerator is proportional to z A_I+t B_I and cancels the channel mass before specialization.

The computation checks 192 direct physical-state sewing identities on three longitudinal frames, 96 slope-cancelled component reads with two transverse choices and two output masks per frame, and reconstructs both attachment columns from these physical reads. Their values agree exactly with the polynomial merger formula. This is a derivation and component calibration of that formula, not an assumption based on its resemblance to a cyclic boundary operator.

## 7. Pole separation before isotropic specialization

Never substitute a null channel mass into a propagator. Use the exactly null conserving family

    p_i(z,t)=h_i+z a_i+t b_i,
    a_i(h_i)=b_i(h_i)=0,      sum a_i=sum b_i=0.

Every channel mass is z A_I+t B_I. At generic h, distinct unordered proper splits give nonassociate linear forms on this transverse space. One can distinguish two splits by varying two opposite dual momenta while annihilating the corresponding individual h's; generic independence of three longitudinal vectors distinguishes the two masses. This is the same pole-clearing argument used for the odd extremal projection.

There are 119 unordered proper eight-point splits:

    28 of type 2|6, 56 of type 3|5, 35 of type 4|4.

scripts/regularity.py supplies three rational families with every B_I nonzero and every minor A_I B_J-A_J B_I nonzero. That is 7,021 nonzero pairwise minors per family. The slope cancellation in section 6 is performed on this regular family before taking the isotropic limit. The full-colour classical 3-by-7 contribution consists of 28 cuts; a fixed cyclic trace coefficient has eight adjacent ones.

## 8. Why the lower source is zero

The eight-point order-three amplitude has degree 8, so its leading possible pole residue in this read has weight 10. The daughter possibilities are:

| Daughter arities | Sum of ceilings | Lower contribution to the weight-ten residue |
|---|---:|---|
| 3+7 | 1+9=10 | A positive-order three-point daughter vanishes; only classical cubic times the unknown upper survives |
| 4+6 | 2+6=8 | Excluded by weight |
| 5+5 | 5+5=10 | The order-one five-point extremal daughter vanishes identically |

For the last entry, the order-one five-point degree is d(5,1)=3, while c_5=5. Section 2's all-direction pole cancellation makes its extremal projection polynomial of transverse degree

    (3-5)/2 = -1.

It is therefore zero, not a nonzero numerator being evaluated on a singular channel. A classical five-point extremal daughter vanishes for the same reason, with still smaller degree. This also excludes classical-five times order-three-five contributions. A positive-order cubic is absent by the unique three-point supersymmetric tensor and the absence of nonzero three-point Lorentz scalar momentum invariants.

The order-one/order-two lower sewing is consequently zero on every surviving cut before the isotropic specialization. Summing traces or cuts cannot change this:

    P = 0.

scripts/census.py records every arity/order allocation and its exclusion. This conclusion does not require the numerical Koerber–Sevrin coefficients. It uses their lower-order supersymmetry and locality, not their presentation. It also explains why this test cannot discriminate the correct order-two representative from another representative whose full lower component trees obey the same assumptions.

## 9. Complete residue coordinates, rank and separator certificate

After eight-point conservation there are seven independent vectors in L. Their 21 maximal minors are dual to the Pluecker coordinates p_ij of Gr(2,7). Degree-ten invariants are quadratic in them:

    231 quadratic monomials - 35 independent Pluecker relations = 196.

At this degree the relations are precisely the quadrics indexed by four distinct labels; the replay reduces them explicitly. There are no omitted higher-degree relations relevant to this calculation.

The scalar residue read is anti-cyclic under eight-label rotation. This sign follows from the odd top gaugino vacua and the odd five-charge stripping volume; it is also checked by the physical component sewing. On the 196-dimensional space the traces of the eight cyclic powers are

    [196, 0, 0, 0, 12, 0, 0, 0].

One way to compute them is to identify the representation, up to a determinant-square twist, with S_(2,2) of the seven-dimensional standard representation of S_8. The twist is trivial on permutations. Its character is

    (p_1^4 + 3 p_2^2 - 4 p_1 p_3)/12,

where p_r is the trace of the r-th power on the standard representation. The alternating cyclic average is 26. The replay also constructs 26 actual projected basis vectors and verifies eightfold rotation on all 196 raw coordinates. Characteristic-zero dimension 26 supplies the upper bound; a nonzero modular minor supplies attainment.

In this basis the attachment matrix is 26-by-2 and has a rational 2-by-2 minor -8. An independent physical-wave rank certificate is

    [  851844   1240788 ]
    [ 1584196   1555900 ],

whose determinant is -640267306848. The full frames and component masks are retained in the results.

For pivot rows I=(i_1,i_2), each of the other 24 rows j gives

    ell_j = e_j - D_j (D_I)^(-1) E_I.

These are independent rational rows and span the complete attachment annihilator. The replay verifies

    ell_j D = (0,0),          ell_j P=0

for every row. The exact attachment solution is T=0; because D has rank two, it is the only solution within this extremal upper space.

## 10. Replay, scope and remaining limitation

Run from this folder with Python 3.11 or later, standard library only:

    python -B replay.py core
    python -B replay.py physical
    python -B replay.py cold

The core run reconstructs the global spaces, exact attachment matrix, all 24 cyclic annihilators, all 194 combined marked annihilators, and the lower-source arity census. The physical run reconstructs the ordinary cubic normalization, state sums, Ward reads, zero-leg chart and two-direction regularity checks. The cold run rebuilds everything and compares the resulting receipts with their frozen SHA-256 hashes. No previous-task Python module or pure-spinor result is imported.

The scripts are finite certificates of the algebraic claims. The global polynomial-extension argument, all-direction pole cancellation and outgoing soft-root argument are proofs in the report, not facts inferred from sample ranks. Numerical fixtures verify their regular charts and normalization conventions.

This completes the requested extremal component pipeline and produces no contradiction with completion. Its limitation is structural: the analogue of the 11D mixed source disappears before the attachment solve. A meaningful nonzero-source positive control would require a different component read or a different order/arity; it cannot be obtained by re-labelling the 24 harmless annihilators as separators. No conclusion about such an additional calculation is claimed here.

## Verified references

1. Internal public I8 order-three paper, source files listed in inputs.json; read-only snapshot. The numerical comparison uses kernel.tex, onshell.tex and evidence.tex. No public source file was changed.
2. Simon Caron-Huot and Donal O'Connell, *Spinor Helicity and Dual Conformal Symmetry in Ten Dimensions*, JHEP **08** (2011) 014, [arXiv:1010.5487](https://arxiv.org/abs/1010.5487), [DOI:10.1007/JHEP08(2011)014](https://doi.org/10.1007/JHEP08(2011)014). Metadata and section II.4 were checked against arXiv. This supports the ordinary on-shell 8+8 Clifford representation; the calculation here supplies its own exterior-coordinate realization.
3. Bernd Sturmfels, *Algorithmic Invariant Theory*, Simons Institute tutorial, 15 September 2014, [slide 23](https://simons.berkeley.edu/sites/default/files/docs/1888/slidessturmfels.pdf). The stated maximal-minor generators and quadratic Pluecker relations were checked directly. The dimension and rank arithmetic in this report is computed here.

