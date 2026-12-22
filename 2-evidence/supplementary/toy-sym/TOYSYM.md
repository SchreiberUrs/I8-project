> **Editorial note (release, 18 November 2026).** Supplementary report by a Codex agent (brief: `BRIEF-toy-sym.md`), preserved as written. A test of the project's method on 10D abelian super-Maxwell theory with the supersymmetric F⁴ deformation, where the all-order answer (supersymmetric Born–Infeld) is known. Result: the order-two Ward extraction forces the six-field coefficient 16/3, matching Born–Infeld exactly, and a necessary eight-field Ward system forces the five F⁸ coefficients to their Born–Infeld values. Scope: the abelian theory has no cubic vertex, so this does **not** exercise the 11D order-three obstruction pipeline (isotropic momenta, the 430-dimensional upper space, the cubic attachment, the separating functional); it validates the order-two "forced coefficient" method and the bookkeeping of free parameters. Not independently audited; see claim X-toy-born-infeld in `../../CLAIMS.yaml`. Copies of third-party papers and a vendored SymPy installation are not redistributed (hashes in `INPUT-HASHES.json`, which `scripts/replay.py` now skips when absent); local machine paths were removed from two JSON files.

# TOYSYM — verdict

**Order two passes an exact, independent six-field Ward extraction.** In the conventions
`L0 = t tr(F^2)/4`, `L1 = a B4`, with

\[
 B_4=T_4-\tfrac14T_2^2,\qquad T_{2k}=\operatorname{tr}(F^{2k}),
\]

the forced bosonic six-field contact is

\[
 \boxed{\displaystyle
 L_{2,[6]}={a^2\over t}
 \left({16\over3}T_6-2T_4T_2+{1\over6}T_2^3\right).}
\]

Thus, if `c` denotes the coefficient of `T6`, **`ct/a^2 = 16/3`**.
Equivalently, if the six-field basis is
`B6 = T6 - (3/8) T4 T2 + (1/32) T2^3`, its coefficient is
`(16/3) a^2/t`. These are action coefficients, with no factorials hidden in the
monomials. This agrees exactly with the Born–Infeld determinant. The independent
`D4F4` coupling at order two is not fixed by this result.

**No nonzero order-three obstruction has been found.** The pure Born–Infeld branch
has a published all-order BV completion. This packet independently checks the
finite Clifford identity used in its abelian master equation, while importing
the published reduction of that master equation to the identity. The component order-three experiment additionally fixes the five bosonic F8
coefficients to the Born-Infeld values by a necessary Ward system. The complete
upper-space problem, including locality and fermions, is recorded below.
This is not a reconstruction of the full 11D isotropic-momentum pipeline.

The scope is deliberate: a necessary Ward system can force a coefficient without
being a sufficient existence proof. Here existence comes from the separately
identified supersymmetric Born–Infeld completion. Enumeration of every possible
higher-point homogeneous invariant at density weight 16 is **not** claimed;
those free directions are retained explicitly in the T3 problem, rather than
silently set to zero in an obstruction argument.

## 1. Deformation problem and parameters

Work locally, formally, classically, in characteristic zero, about the free
10D N=1 abelian Maxwell multiplet `(A_mu, chi)`, with one Majorana–Weyl spinor.
There are 16 unbroken supersymmetries. Take a mostly-plus physical metric and
complexify when evaluating amplitudes. The exact calculation uses a rational
Witt metric related to its complexification. Write

\[
 S=S_0+\beta S_1+\beta^2S_2+\beta^3S_3+\cdots,\qquad
 w(\beta)=-4,\quad w(A)=1,\quad w(F)=2,\quad w(\chi)=3/2,
 \quad w(\partial)=1.
\]

A common inverse gauge-coupling factor is suppressed; these are the usual SYM
engineering weights, not canonically rescaled 10D field dimensions. The density
in `Sj` has weight `4+4j`. Thus beta has the weight of alpha-prime squared. Keeping
only integer powers of beta is a specified subproblem, not a claim that the full
open-string alpha-prime expansion contains only even powers. For example a
`D6F4` four-point seed belongs to alpha-prime to the fifth power and is outside
this beta grading.

The kinetic coefficient `t` is nonzero. With real-field conventions one may use
`L0 = -t F_mu nu F^mu nu/4 + t bar(chi) slash(partial) chi/2`, with the corresponding
Majorana and gamma conventions fixed consistently. Its photon term equals
`t T2/4`. The computations use real rational Fourier symbols `partial -> p` and
strip the common factors of `i`; they use the same convention for contacts and
propagators.

The BV action must include ghosts, antifields, and the deformation of the
supersymmetry transformations. A bracket of the antifield-free interaction
Lagrangians alone would be zero and is not the deformation problem. With
`s0=(S0,-)`,

\[
 s_0S_1=0,\qquad s_0S_2=-\tfrac12(S_1,S_1),\qquad
 s_0S_3=-(S_1,S_2).
\]

Equivalence means local field/BV canonical redefinitions and total derivatives.
Fixing lower representatives transports the source and the contact together.

### Explicit four-point free data

Let `K4` be the complete four-point supervertex whose photon component is the
multilinear coefficient of `B4`. Set
`sig2=s^2+tM^2+u^2`, `sig3=s tM u`, where `tM` is a Mandelstam variable, not the
kinetic coefficient, and `s+tM+u=0`. Bose-symmetric four-point scalar factors form
`Q[sig2,sig3]`. Consequently the four-point data through this order are

| beta order | density weight | independent four-point seed | parameter |
|---|---:|---|---|
| 1 | 8 | `K4` (`F4`) | `a` |
| 2 | 12 | `sig2 K4` (`D4F4`) | `b` |
| 3 | 16 | `sig2^2 K4` (`D8F4`) | `d` |

The relevant polynomial degrees are 0, 2, and 4 in Mandelstam variables; each
has one generator. The construction of the complete four-point invariant by
applying a symmetric differential polynomial to the F4 supervertex is described
in [RE, sections 3-4]. The count is replayed in `scripts/structure.py`. In
particular, no Bose-symmetric `D2F4` seed survives `s+tM+u=0`.

At order two, the parity-even photon six-field density has precisely the three
trace structures `T6,T4 T2,T2^3`. A possible parity-odd scalar polynomial of a
single 10D two-form is its degree-five Pfaffian times an even trace polynomial;
there is no degree-six one. Our rank-three necessary Ward matrix excludes any
nonzero homogeneous supersymmetric change in this bosonic F6 projection. The additional all-boson projection certificate below excludes an otherwise
hidden purely fermionic six-field supervertex in the ordinary on-shell problem.
The standard component analysis at alpha-prime fourth order distinguishes the
forced `F6` completion and the independent `D4F4` term, and excludes `D2F5` in
its stated (through two-fermion) calculation [CDE, section 3.2]. We do not turn
that fermion truncation into a proof of a complete all-fermion cohomology count.

### Closing the ordinary order-two homogeneous problem

The following argument uses local polynomial scattering amplitudes modulo the
usual free equations and integration by parts. It is not a theorem about the
supported BV/local-cohomology modules of the 11D project.

For `n>=4`, the tensor product of `n` free massless multiplets is a Clifford
module of dimension `2^(4n)`. On a generic conserved shell, the 16 total
supercharges span an independent isotropic subspace of its `8n` Clifford
operators. Their common kernel therefore has dimension `2^(4n-16)`. For
`n=5,6,7`, its even-fermion part has dimensions `8,128,2048`.

`scripts/bosonic_projection.py` computes the projection of this *whole* even
kernel onto the all-boson states, without imposing SU(4) invariance. At rational
4D frames it finds full ranks `8,128,2048`, using nonzero minors modulo 1009.
Each block records its selected rows and nonzero pivot product. This is an
exact characteristic-zero rank certificate: the minor is an integer and its
nonzero residue proves it is nonzero over Q. No modular zero is used to prove
vanishing. The script constructs `delta8(Q)` times all even monomials in the
`4(n-4)` residual Grassmann variables, with each component computed by small
determinants. Thus the upper dimensions are known, not guessed from sampling.

The 4D frame is a smooth point of the full 10D conserved null shell, with
nonzero external momenta. The total-charge rank is already the maximum 16.
The charge-kernel and external-state spaces are vector bundles in a neighborhood
of that point. A nonzero projection minor remains nonzero on a nonempty open
set of 10D kinematics. Consequently a polynomial supersymmetric amplitude
whose *every* bosonic component vanishes identically cannot have a purely
fermionic remainder, for these multiplicities. This argument concerns ordinary
on-shell amplitudes; it does not identify or discard separately supported
cohomology on a degenerate momentum stratum.

Apply this to the density of weight 12:

- Four points give the single `D4F4` seed `b` already listed.
- Five points have only MHV and conjugate-MHV SU(4)-singlet superamplitudes.
  Generic five-point momenta fit in 4D. Their photon momentum degree is seven,
  below the local MHV minimum nine, so both sectors vanish. All partners vanish.
- Six points have no homogeneous bosonic F6 contact by the rank-three test;
  the rank-128 projection now excludes an invisible fermionic remainder.
- Seven points cannot have a bosonic contact at weight 12, because `w(F7)=14`;
  the rank-2048 projection excludes a fermionic-only supervertex.
- Eight points could only be a derivative-free `chi^8` scalar. An exact D5
  Weyl-character alternating sum gives singlet multiplicity zero in
  `exterior^8(16)`. The same script checks this, with degrees zero and sixteen
  as singlet controls and degree four as another zero.
- Higher multiplicities are excluded by the minimum field weight `3/2`.
  Positive-weight two-point terms are equation-of-motion redefinitions; the
  single abelian multiplet has no higher-derivative three-point supervertex
  (the three-point SUSY seed is the antisymmetric Yang-Mills vertex and all
  Mandelstam invariants vanish).

The same rank-eight argument removes five-field freedom at weight eight;
together with the unique four-point seed it also fixes the first-order list.
Thus the **ordinary on-shell homogeneous order-two freedom is just `b D4F4`**.
This also clarifies why merely citing a two-fermion truncation would have been
insufficient. The six-dimensional classification [BIv] is a useful cross-check,
but its footnote 8 explicitly leaves possible Chern-Simons superspace densities
outside its analysis; it is not used as an unqualified completeness theorem here.

### Higher-point freedom retained at order three

For an `n`-photon contact at beta order `j`, the momentum degree is
`4+4j-n`, and the number of derivatives additional to the field strengths is
`4+4j-2n`. The candidate bosonic sectors at order three are therefore

| multiplicity | density sector | status here |
|---:|---|---|
| 4 | `D8F4` | one explicit free supervertex, coefficient `d` |
| 5 | `D6F5` | absent in the ordinary on-shell problem by the five-point Bose test below |
| 6 | `D4F6` | mixed `a b` source plus any independent homogeneous Ward kernel |
| 7 | `D2F7` | retain its full homogeneous Ward kernel if odd-field interactions are admitted |
| 8 | `F8` | `a^3/t^2` source; five bosonic trace coordinates, all fixed by the necessary Ward test in section 7 |

At five points, weight 16 gives momentum degree 11. Locality of the MHV
supervertex makes its `delta8(Q)` prefactor polynomial, with one angle bracket
and six square brackets. Fixing the angle to `<12>` forces square-bracket
incidences `(3,3,2,2,2)` on the five legs. There are 29 graph monomials and seven
orbits under the stabilizer `S2 x S3` of that angle. Every orbit has an
opposite-sign stabilizer witness, so its Bose symmetrization vanishes before
using Schouten or momentum conservation. `bosonic_projection.py` records all
seven witnesses. The conjugate sector is identical. These are the only
five-point SU(4)-singlet sectors, so `H(3,5)=0` in the ordinary on-shell problem.
This does not assume field-sign parity as an extra symmetry.

This table lists sectors, **not an assertion that every remaining entry is an independent
invariant**. Precisely, define `H(j,n)` as the kernel of all 16 linearized Ward
operators on the global local, Lorentz-covariant, graded-symmetric on-shell
`n`-particle module of the displayed weight, modulo free equations and total
momentum. Take independent coefficients `z(j,n,r)` for a basis of each such
kernel. The uncomputed kernels remain unknown parameters of the problem. The explicit
five-coordinate eight-field test below excludes a homogeneous invariant with a
nonzero bosonic F8 projection; it does not by itself exclude a class whose
purely bosonic projection vanishes.
The finite construction in section 6 specifies how to determine them. The
all-field invariant web discussed in [RE] is explicitly conjectural; its
four-point construction is not a completeness theorem for these higher-point
kernels. This write-up answers the free-parameter bookkeeping in that explicit
form and does not claim an exhaustive named basis for every H(j,n). Purely
fermionic classes, if any, must be included in the same full multiplet module;
they cannot be excluded by photon power counting alone.

One may consistently select the field-sign-even Born–Infeld branch; it has
`b=d=0` and zero additional homogeneous seeds. We use that branch for the
all-order positive control, without claiming it is the unique supersymmetric
EFT. In the ordinary on-shell problem, an order-two choice is
`S2_particular + b I_D4F4`. A claim about extra supported BV classes would
require a different cohomological analysis, which is not part of this packet. Likewise `S3_particular + d I_D8F4 + Z3` is an affine space only
once the order-three source has been shown exact for the chosen lower branch.

“Forced” at order two means: for fixed `t,a`, every supersymmetric extension
has the displayed F6 projection in the chosen local representative, independent
of `b`. An independent four-point vertex cannot contribute to a six-point tree
at the same order because the undeformed abelian theory is free. At order three
we do not call a whole contact forced without quotienting the full homogeneous
kernel. In particular, an eight-point test cannot fix `d`. The `a b` sewing has
six external fields, whereas `a` sewn with the six-field particular has eight.

## 2. First-order amplitude and the Ward implication used

The 10D first-order photon interaction is `a B4 = (a/24) t8 F4`, where the last
identity fixes the `t8` convention on four equal field strengths. Its unique
standard supersymmetric F4 completion is the first-order seed [CNT]. It is
sufficient to specify its on-shell supervertex for the calculation.

Reduce momenta to four dimensions while retaining internal polarizations of
the 10D vector as the six scalars of N=4 Maxwell. Use the superfield
`Phi=g+ + eta_A psi^A + (1/2) eta_A eta_B phi^AB + ... + eta_1 eta_2 eta_3 eta_4 g-`,
with consistent phases fixed by four-point components. In the rational metric
used by the scripts, `p=lambda tensor tilde(lambda)` and
`p_i dot p_j=<ij>[ij]`. Thus `(p_i+p_j)^2=2<ij>[ij]`.
Normalized helicity representatives are

\[
 e_i^+={r\otimes\widetilde\lambda_i\over\langle r i\rangle},
 \qquad e_i^-=-{\lambda_i\otimes\widetilde r\over[i\widetilde r]}.
\]

The minus sign is a state phase; the six-point zero tests are unaffected by it.
A complete four-point restricted supervertex is

\[
 {\cal A}_{4,1}=16a\,\delta^8(Q){[34]^2\over\langle12\rangle^2}.
\]

At four points the apparent denominator cancels in every component using the
four-point momentum identities. Generic conserved four-point momenta span at
most three dimensions, so they can be placed in this 4D subspace; its photon,
six scalar, and eight fermion states cover the full 10D physical multiplet.
The covariant F4 lift therefore supplies the full four-point amplitude, not
merely a photon truncation. This formula specifies all fermionic partners
on the restricted kinematics; the lift is the 10D F4 invariant. The factor 16
is independently checked by contraction, and the later eight-point code checks
all 168 R-charge-balanced four-boson components and their relative scalar and
helicity phases.

Why the tested six-point amplitudes must vanish:

1. Grassmann degree below eight is forbidden by the eight multiplicative
   supercharges. This gives the all-plus and two-scalar/four-plus zeros.
2. A four-point vertex has Grassmann degree eight. Sewing two such complete
   vertices and summing the internal N=4 multiplet subtracts four, giving degree
   twelve. Thus the six-point degree-eight (MHV) amplitude has no pole residues.
3. It must therefore be a local MHV supervertex. At six generic conserved
   momenta, a local MHV supervertex is `delta8(Q) f`, with `f` polynomial: the
   angle-bracket factors of the different negative-helicity components have
   no common divisor. Locality of every component forbids a denominator in `f`.
   Little-group weight `-2` on all six legs requires at least six square
   brackets in `f`, hence momentum degree at least `4+6=10`. Our amplitude has
   degree six. It is zero.

This locality mechanism is also described in [CHW, section 2.1]; that source
was checked after the rational extraction. This last statement is a Ward-plus-locality argument, not electromagnetic
self-duality or an assumption that Born–Infeld amplitudes vanish. It also applies
to MHV components with four scalars and two positive-helicity photons. Those
components are essential for recovering information invisible in pure 4D photons.

At tree level with all external particles bosonic, no internal fermion line can
occur: fermion lines would have to end on external fermions or form a loop.
Consequently the lower source in these components uses only the bosonic quartic
vertex. The higher-fermion part of S1 is not needed for the contractions.

## 3. Exact six-point extraction

Use a six-dimensional subspace of the complexified 10D vector space, with
nonzero metric entries
`G03=G30=1`, `G12=G21=-1`, `G45=G54=1`. The other four dimensions decouple from
these bosonic currents. Put `Fi = pi tensor (G ei) - ei tensor (G pi)`.
Polarize the densities by extracting the coefficient of `x1 ... xn` from
`F=sum xi Fi`; this includes all permutations, not a vertex divided by `n!`.

For the first frame the undotted spinors are
`(1,1),(1,2),(1,3),(1,4),(1,0),(0,1)` and the dotted spinors are
`(1,2),(3,-1),(-2,3),(2,1),(-4,-5),(-9,-13)`.
All momenta are null and sum to zero; all ten unordered three/three channel
masses are nonzero. The scripts check these properties. The reference spinors
used for unnormalized zero-test polarizations are `(1,7)` and `(2,5)`.

For each partition `A|Ac` with three legs on each side, let `p=sum_A pi`.
The quartic current is the coefficient of an internal polarization in
`B4(legs_A,(-p,e))`. With lower-index currents `JL,JR`, the exchange is

\[
 E_6=-{a^2\over t}\sum_{\{A,A^c\}}{J_L\,G^{-1}J_R\over p_A^2}.
\]

The sign follows by eliminating a Gaussian field, `-J K^{-1} J/2`; the two
orientations of the unordered cut cancel the `1/2`. The kinetic symbol between
opposite-momentum waves is `t p^2 G` in the stripped-symbol convention. Each
current is transverse, checked exactly.

Set `t=a=1` and write the unknown contact as `x T6+y T4 T2+z T2^3`.
The Ward equation is `contact + E6 = 0`. Three primitive integer rows from the
computed source and contact columns are

\[
 \begin{pmatrix}
 1&4&16\\
 15&28&48\\
 -60183&4802&12936
 \end{pmatrix}
 \begin{pmatrix}x\\y\\z\end{pmatrix}
 =
 \begin{pmatrix}0\\32\\-328424\end{pmatrix}.
\]

They are respectively all-plus, two-minus/four-plus, and
`phi phi phibar phibar + +`. The determinant is **15914880**, and rational
elimination gives `(x,y,z)=(16/3,-2,1/6)`. The Born–Infeld coefficients are not
inputs to `ward6.py`. The second frame supplies further rows, including the
independent primitive scalar row `(-333,368,1152 | -2320)`.

The two photon rows alone give `x-8z=4` and `y+6z=-1`; they do not determine the
10D answer. This is a useful warning against using an undersized test space.

`controls.py` recomputes all 24 six-field contact entries with explicit matrices
and subset dynamic programming, independently of the rank-one cyclic-word
implementation. It also checks 60 off-shell current components, extra regular
frames, gauge shifts, and a leg permutation. Deliberately replacing `x` by
`x+1` gives residual `-47183472` on the first scalar row. That is an order-two
negative control, not an order-three obstruction.

## 4. Independent Born–Infeld comparison

Define

\[
 L_{\rm BI}=-{t\over b_{\rm BI}^2}
 \left(\sqrt{\det(1+b_{\rm BI}F)}-1\right),
 \qquad b_{\rm BI}^2={8a\beta\over t}.
\]

The determinant is the analytic formal branch with constant term one. The
Lorentzian formula is equivalent to `sqrt(-det(eta+bBI F_mu nu))` after factoring
the metric determinant. Expand using

\[
 \sqrt{\det(1+bF)}=
 \exp\left[-\sum_{k\geq1}{b^{2k}\over4k}T_{2k}\right].
\]

The `b^4` and `b^6` terms of the square root give exactly the six-field result
above. `structure.py` generates the series with rational polynomial arithmetic
and compares it to the previously solved Ward vector. In conventional
`beta=bBI^2`, unit kinetic normalization, the quartic and sextic terms read

\[
 L=\tfrac14T_2+
 \beta\left(\tfrac18T_4-\tfrac1{32}T_2^2\right)+
 \beta^2\left(\tfrac1{12}T_6-\tfrac1{32}T_4T_2+
                  \tfrac1{384}T_2^3\right)+O(\beta^3).
\]

For the eight-field positive control, the same independent expansion predicts

\[
 L_{3,[8]}={a^3\over t^2}
 \left(32T_8-\tfrac{32}{3}T_6T_2-4T_4^2
       +2T_4T_2^2-\tfrac1{12}T_2^4\right).
\]

This is a candidate solution from the known action, not by itself a Ward
verification. The complete supersymmetric action exists with the same bosonic
determinant: the gauge-fixed D9 action is given in APS equations (85), (89),
with unbroken transformations in (90)–(92). It has only a vector and one MW
fermion as physical fields. Field redefinitions are needed when comparing its
fermion coordinates with a minimal component expansion in beta.

## 5. BV positive control and exact algebraic check

Cederwall–Karlsson [CK, section 5.1] give a pure-spinor BV representative

\[
 S_{\rm PS}=\int[dZ]\left\{\tfrac12\Psi Q\Psi+
 {k\over4}\Psi(\lambda\gamma^i\widehat\chi)\Psi
                 (\lambda\gamma^j\widehat\chi)\Psi\,
                 \widehat F_{ij}\Psi\right\},\qquad k\propto\beta.
\]

Here `Psi` is the BV superfield; the hatted objects are the published physical
field operators, not extra physical particles. Their equations (5.4)–(5.6)
reduce the self-antibracket of the interaction to the completely antisymmetric
six-vector part of

\[
 (\bar\lambda\gamma^{abc}r)(\bar\lambda\gamma^{ijk}r).
\]

The free-interaction bracket vanishes. If the six-form above is zero, the action
with only the quartic interaction obeys the full master equation. In this
resolution the beta-squared and beta-cubed coefficients can be zero; component
elimination generates the nonzero F6 and F8 contacts. Do not identify vanishing
higher superfield vertices with vanishing higher component interactions.

The following part is checked anew. Realize `Cl(5,5)` on the 32-dimensional
exterior algebra of a five-space. Clifford vectors are five wedge operators
and five contractions. Put the nonzero pure spinor `bar(lambda)` in its vacuum
orbit. Linearizing its purity condition gives an 11-dimensional tangent space
for `r`, consisting of degree zero and degree two forms. The spinor pairing is
the top-form pairing. To obtain a nonzero
`<vacuum, Gamma_[abc] r>`, all three Clifford operators must be wedges and `r`
must have degree two. Hence the three-form is supported on a five-dimensional
isotropic subspace. Its six-form square is zero. Spin covariance extends this
identity to every nonzero pure spinor; the numerator is also zero at the cone
vertex. This is a polynomial identity, not a random-point test.

`scripts/pure_spinor.py` checks all 3200 Clifford anticommutator actions,
computes the tangent space and all 120 three-form components, finds the ten
supported components, and checks all `choose(10,6)*choose(11,2)=11550` six-form
coefficients with Grassmann-odd `r` exactly.

**Imported versus verified:** the operator definition, integration measure,
free-interaction closedness, and reduction of the BV bracket to this numerator
are imported from CK. The numerator identity is replayed here. The
identification with the physical Born–Infeld multiplet is supported separately
by the D9 action; a new component BV homological transfer is not supplied.
Thus this proves the positive control conditional on the stated published BV
realization. It is not a fresh, stand-alone verification of every component
master equation.

For nonzero `b`, there is additionally the six-field order-three mixed source
`a b (I_F4,I_D4F4)`. This packet does not infer its exactness from the `b=0`
Born–Infeld action. The eight-field `a^3` question is separate by valence.

## 6. T3 component upper space and attachment problem

The free abelian theory has **no classical cubic vertex**. In particular, copying
the 11D nine-leg-to-ten-leg cubic attachment matrix would give the wrong test.
The appropriate analogue uses the free supersymmetry Ward map on the unknown
local eight-point contact itself.

Let `U8` be the finite vector space of local, Lorentz-covariant, gauge-invariant,
graded Bose/Fermi-symmetric eight-field contacts of engineering weight 16, modulo
integration by parts, free equations and identities. It includes every fermion
sector, not just five photon trace monomials. Define

\[
 D:U_8\longrightarrow V_8,\qquad D(C)=(Q_\alpha C)_{\alpha=1}^{16}.
\]

Here `V8` is the corresponding polynomial spinor-valued on-shell Ward module,
with momentum conservation imposed globally. Its image must be generated by
actual global polynomial contacts; a kernel computed only on a sampled frame
is not an upper-space theorem.

The complete lower eight-point tree is

\[
 E_8=\sum_{56\ {4|6}\ {\rm trees}}V_4K^{-1}V_6
       +\sum_{280\ {4|4|4}\ {\rm trees}}V_4K^{-1}V_4K^{-1}V_4,
\]

with the elimination signs fixed as in the scripts (one edge negative, two
edges positive) and with full internal multiplet sums for components containing
fermions. The required equation is

\[
 D(C_8)=P_8,\qquad P_8=-Q E_8.
\]

Ward-closed lower residues cancel the physical poles in `Q E8`. This cancellation
must be established before any specialization to an isotropic locus. Equivalently,
clear a common product of distinct channel masses and impose the polynomial
identity on the conserved shell, keeping the locality restriction on `C8`.

A separating functional is a rational row `ell` on the finite target coordinates
with `ell D=0`. A genuine obstruction requires both a complete spanning upper
space and `ell P8 != 0`. For a positive result, exhibit a global contact with
`D C8=P8`; sampling or absence of a separator on an incomplete set of rows is
not enough. Independent homogeneous eight-point invariants form `ker D`.

A constructive upper-space enumeration uses eight labelled factors with `2r`
fermions, `8-2r` field strengths, and `r` explicit derivatives, `r=0,...,4`.
Pair spinors with the complete chiral gamma basis (ranks 1,3,5, with duals
included), contract all vector indices with metrics and at most one epsilon,
and distribute the derivatives over the eight factors. Polarize, impose graded
permutation symmetry, then quotient Fierz, Bianchi, free-equation, and total
momentum relations over Q. Apply the free SUSY transformations to each surviving
column. This is a finite, reproducible construction of `U8` and `D`, though the
full construction is not run in this packet.

For the general order-three problem repeat by field number and use
`d=16-2 nF-(3/2)nChi >=0`, with `nChi` even, instead of assuming that every
allowed term has eight fields. This retains potential higher-fermion homogeneous
sectors. The four-point column is already known; the mixed six-point source
requires the chosen `D4F4` completion as input.

### Size estimates

The following exact counts or conservative generator bounds are regenerated
by `structure.py`.

| quantity | size | interpretation |
|---|---:|---|
| bosonic no-extra-derivative F8 trace basis | 5 | partitions of 4 |
| quartic–sextic eight-point graphs | 56 | `choose(8,3)` |
| three-quartic eight-point graphs | 280 | `8!/(2! 3! 3! 2!)` |
| raw even-fermion physical state tensor at one frame | 2,147,483,648 | half of `16^8`; not number of invariant coefficients |
| 16 Ward rows times that count | 34,359,738,368 | deliberately unreduced component ceiling |
| 4D SU(4)-singlet supersymmetry solution functions at 8 points | 177 | `1+35+105+35+1` across Grassmann sectors |
| crude labelled contraction generator bound for U8 | 289,241,414,908,245,273 | upper bound before identities; not a rank or expected running time |

The last bound sums over gamma ranks, derivative placements, spinor pairings,
and vector matchings for a fixed assignment of the labelled fermion and field-
strength positions; polarization subsequently includes every species assignment.
It massively overcounts contractions killed by symmetry.
It explains why naive index enumeration is a poor implementation choice. The
4D count comes from GL(4) rectangular representations `(4^k)`, `k=0,...,4`, via
the Weyl dimension formula. Four-dimensional Ward solutions still need 10D
Lorentz uplift and global polynomial locality checks.

A practical implementation should start with representation/character reduction
or the pure-spinor representative, use rational reduced momenta to find pivots,
and certify the surviving matrices over Q. A modular nonzero minor proves a
lower rank bound; modular zeros do not prove the annihilation needed for an
obstruction.

## 7. Component order-three experiment

The eight-point scripts evaluate the five F8 trace contacts and every bosonic
lower tree, with the six-field coefficients read from the solved order-two
output. The first experiment imposes only all-plus and MHV necessary zeros.
Its exact reduced system has rank three:

\[
 x_8-12u-96v=16,\quad y_8+8u+64v=0,\quad z_8-u-24v=-4,
\]

where `(x8,y8,z8,u,v)` multiplies
`(T8,T6 T2,T4^2,T4 T2^2,T2^4)` in units `a^3/t^2`.
The Born–Infeld point `u=2,v=-1/12` satisfies these relations.
The two remaining directions must not be discarded. A second experiment
constructs the 35-function NMHV Ward image and compares additional bosonic
components; its 105 stored component rows have Ward-image rank 35 and joint rank 35.
In fact the reduced physical amplitude is zero for every one of these rows
for arbitrary `u,v`: this sector supplies no further coefficient constraint.
The frozen data are in `results/ward8susy.json`. A separate N2MHV calculation
uses the 105-dimensional degree-four Pluecker-coordinate space of Gr(2,4);
the matrix uses all scalar flavors of the reduced 10D vector. A modular
rank-105 plane-evaluation minor certifies that its 105 generators span this
SU(4)-singlet Ward solution space. The coefficient arithmetic itself is rational.

The 150 frozen rows give joint rank 107 in 105 Ward-image coordinates
plus `u,v`, forcing `u=2` and `v=-1/12`. Hence the bosonic contact vector is
exactly `(32,-32/3,-4,2,-1/12)`, in agreement with the independent determinant
expansion. The remaining frozen rows provide consistency checks.

The Ward basis can be reproduced without superamplitude software. With dotted
reference legs 4,5 (zero-based), put
`m_iA=[45] eta_iA+[5i] eta_4A+[i4] eta_5A`, `i=0,1,2,3`. Take
`delta8(Q) delta4(m_v) delta4(m_w)` for two vectors `v,w` in this four-space.
Every component is a degree-four polynomial in the six Pluecker coordinates
`p_ij=v_i w_j-v_j w_i`. Reduce by
`p03 p12=p02 p13-p01 p23`; the 105 standard degree-four monomials form the
basis. Component coefficients are products of four 4-by-4 determinants, with
the Grassmann reordering sign included. `verify8.py` compares this construction
with direct plane evaluations and verifies the exact ranks and fitted values.

This is stronger than inserting the determinant coefficients into a test, but
still only a necessary component system at one regular rational momentum frame.
Its rank suffices to force the five *constant* F8 coefficients and exclude
a nonzero homogeneous change of them. It does not prove that every remaining
fermionic component has a global polynomial completion. The independent BV
positive control in section 5 and the full construction in section 6 have
different, explicitly stated roles.

## 8. Replay, provenance, and limits

The arithmetic in the result-producing scripts is Python integer arithmetic and
`fractions.Fraction`; no floating-point rank decisions occur. The clock printed
by the eight-point experiment is diagnostic only. Input and script hashes are
recorded separately. PDF extraction and rendering are source-reading tools,
not ingredients in the mathematical replay.

Final verification: all 260 frozen eight-point physical component rows were
regenerated successfully (five MHV/forbidden, 105 NMHV, 150 N2MHV), along with
168 four-point state normalization checks. The full physical replay exited
zero in about 27 minutes. The final core replay, including the new all-boson
projection, Weyl-character and five-point Bose checks, exited zero in 54 seconds.
`INPUT-HASHES.json` freezes 48 input files. `results/FINAL-VERIFICATION.json`
records both phases and confirms that the physical pipeline and frozen tables
were unchanged when the additional invariant certificate was added to the
replay entry point. The complete logs and receipts are retained.

Read `README-replay.txt` for the replay commands and result map. The public I8 release is used only as a read-only methodological input. No
public files are changed, and no helper agents are used.

What this test exercises: BV order bookkeeping; separation of independent
homogeneous seeds from forced contacts; ordinary on-shell Ward identities;
exact kinetic sewing; finite coefficient extraction; independent contraction
controls; comparison with an external completion; and the distinction between
necessary finite tests and a complete upper-space statement.

What it does not exercise: the 11D stationary/Ward comparison, supported local
cohomology and extension over isotropic/soft strata, the 430-dimensional
nine-leg bound, the classical cubic attachment, the specific 11D separating
functional, or a complete component 10D eight-field fermionic matrix. Passing
this smaller positive control is useful but does not certify those 11D steps.

## References and citation checks

- **CNT:** Cederwall, Nilsson, Tsimpis, [D=10 Super-Yang–Mills at O(alpha-prime squared)](https://arxiv.org/abs/hep-th/0104236), JHEP 0107 (2001) 042. Full first-order supersymmetric seed; the companion [hep-th/0102009](https://arxiv.org/abs/hep-th/0102009) describes spinorial cohomology and field redefinitions. [hep-th/0110069](https://arxiv.org/abs/hep-th/0110069) is *Spinorial cohomology and maximally supersymmetric theories*, not a component order-three Born–Infeld calculation.
- **CDE:** Collinucci, de Roo, Eenink, [Derivative corrections in 10-dimensional super-Maxwell theory](https://arxiv.org/abs/hep-th/0212012), equations (3.1)–(3.2). The paper explicitly truncates to two fermions; its stronger introductory wording must be read with that qualification.
- **APS:** Aganagic, Popescu, Schwarz, [Gauge-Invariant and Gauge-Fixed D-Brane Actions](https://arxiv.org/abs/hep-th/9612080), Nucl. Phys. B495 (1997) 99–126. This is the directly useful gauge-fixed follow-up to the brief's [hep-th/9610249](https://arxiv.org/abs/hep-th/9610249), *D-Brane Actions with Local Kappa Symmetry*.
- The other two brane citations in the brief are verified: Cederwall et al., [hep-th/9611159](https://arxiv.org/abs/hep-th/9611159), *The Dirichlet Super-p-Branes in Ten-Dimensional Type IIA and IIB Supergravity*; Bergshoeff–Townsend, [hep-th/9611173](https://arxiv.org/abs/hep-th/9611173), *Super D-branes*.
- **BIv:** Buyucli and Ivanov, [Higher-dimensional invariants in 6D super Yang-Mills theory](https://arxiv.org/abs/2105.05899), sections 6-7 and footnote 8. Its stated exclusion of Chern-Simons-type densities is retained.
- **RE:** de Roo and Eenink, [The effective action for the 4-point functions in abelian open superstring theory](https://arxiv.org/abs/hep-th/0307211), sections 3-4; linearized four-point construction and the stated all-field conjecture.
- **BHLStW:** Bossard, Howe, Lindstrom, Stelle, Wulff, [Integral invariants in maximally supersymmetric Yang-Mills theories](https://arxiv.org/abs/1012.3142), section 2.4.
- **HLW:** Howe, Lindstrom, Wulff, [D=10 supersymmetric Yang-Mills theory at alpha-prime fourth order](https://arxiv.org/abs/1004.3466), conclusion.
- **CHW:** Chen, Huang, Wen, [Exact coefficients for higher dimensional operators with sixteen supersymmetries](https://arxiv.org/abs/1505.07093), section 2.1 and appendix B.
- **CK:** Cederwall–Karlsson, [Pure spinor superfields and Born–Infeld theory](https://arxiv.org/abs/1109.0809), section 5.1, equations (5.1)–(5.6). The formula pages were rendered and visually inspected.
- Drummond, Heslop, Howe, Kerstan, [Integral invariants in N=4 SYM and the effective action for coincident D-branes](https://arxiv.org/abs/hep-th/0305202). Its four-dimensional higher-field invariants cannot simply be asserted to lift to 10D.
- Chang, Lin, Wang, Yin, [Deformations with Maximal Supersymmetries Part 1](https://arxiv.org/abs/1403.0545). Its large-rank single-trace classification is not an exhaustive classification of the abelian problem: the authors explicitly discuss this distinction near the end. We do not use it to remove unknown U(1) contact directions.

Status: derived and replayable by one agent; not independently audited. The
independent formulas in the scripts are cross-checks, not a second-agent audit.
