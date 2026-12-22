# REPORT (stage 2) — Five-dimensional inputs and the first three numbers

Answer to `BRIEF-5d-stage2.md` of 20 November 2026. Written without access to the project. All computations are in
`scripts/`, the machine-readable inputs in `inputs/`, the logs in `outputs/`.

Notation as in `REPORT-5d.md`. "Order-three paper" is the released paper supplied with this brief; "paper 3" is the
two-loop draft supplied with the first brief. Status labels: **[computed exact]**, **[proved]**, **[assumptions]**,
**[heuristic]**, **[not done]**. "Computed exact over $F_P$" means: exact ranks over the prime field with
P = 2147483629 at random rational kinematics, stable under doubling the number of points.

Everything here is about five dimensions: control and calibration material, not evidence about eleven dimensions.

---

## 0. Verdict

**The three numbers.**

| # | Number | Result | Status |
|--|-----------------|------------------------------------------------|----------------|
| 1 | weight-six candidate space, lowest valence | three fields: 0 (no tensor with one supersymmetry ghost exists at this degree). Four fields: 0, in the model of §4; also 0 at weights 2, 3, 4, 5. Five fields, the first valence where it can be nonzero: not computed. | computed exact over $F_P$; premises (M1)–(M4) of §4.1 |
| 2 | dim Ann(im D₅) | not obtained. The construction that defines D in the order-three paper has no five-dimensional counterpart (§5). The object that replaces it is defined; its first nontrivial instance is at five fields and was not computed. | reason: computed exact / proved; replacement: not done |
| 3 | three-point seed | agrees, at the level of signs, with supersymmetry and with my earlier script 05. Agrees with arXiv:2201.04690 in all magnitudes and in the C F F term; one relative sign there has to be settled from the PDF (§3.3). | computed exact |

**What was built (S1, S2).**

* An on-shell superspace for the 5D minimal multiplet with exact rational kinematics adapted to L ⊕ L* ⊕ Ce. All
  conventions are in `inputs/conventions.json` and are checked by script 10.
* The complete cubic vertices of S₀ and the complete cubic seed of S₁, with fermions, as the two unique
  supersymmetric three-point functions (`inputs/three_point.json`). The bosonic on-shell terms of S₁ with
  three-point content, derived from arXiv:2311.00679, are in `inputs/S1_bosonic_onshell.json`.
* S₁ at valences 4 and 5 was not constructed. At valence 4 it is uniquely determined by the seed (§4.3). The
  four-fermion terms and the antifield-quadratic term of S₀ are not provided (§2.3).

**The certificate (S3)** was not obtained in the form asked for. No elimination of auxiliary fields beyond first
order was carried out. What stands in its place is §6: at four fields the second-order completion exists and is
unique, and the third-order equation is empty; the first place where the certificate has content is five fields.

**Five findings that change the plan.**

1. *No cubic or quartic coupling of weight 1 or 3.* Supersymmetric cubic structures of weight 1 and 3 exist but
   have the wrong exchange symmetry for a single multiplet; there is no supersymmetric quartic contact of
   weight 3. This closes, at valences 3 and 4 and including fermions, the proviso left open in stage 1
   **[computed exact]**.
2. *No H₂ at valence 3 or 4.* There is no supersymmetric contact of weight 4 with three or four fields. A
   homogeneous second-order term, with or without off-shell origin, starts at five fields or more
   **[computed exact over $F_P$, in the model]**.
3. *The plane detector does not transcribe.* In 11D six supercharges cost seven units of weight, more than two
   internal top states supply; in 5D two supercharges cost one unit and two internal top states supply four.
   The extremal coefficient is not polynomial in 5D and there is no balance condition that closes the identity
   on finitely many tensors **[computed exact; ceiling confirmed at three legs]**.
4. *Three supersymmetric quartic contacts at weight six.* Degree 8 is the first degree with a supersymmetric
   four-point contact, and there are exactly three, all $SU(2)_R$ singlets. Their four-graviton parts span three of
   the four dimensions of quartic Weyl contractions. So the four-point part of S₃ is free with three parameters,
   and nothing obstructs it **[computed exact over $F_P$, in the model]**.
5. *Two statements of my stage-1 report are superseded* (§7): the valence arithmetic of its §2.4, and the
   expectation that the 5D detector lives on the isotropic plane.

**One error of mine was found and corrected during this stage** (§4.2): the first version of the four-point
enumeration mixed degrees. The table of §4.2 is computed with the corrected code and a check that detects the
error.

---

## 1. Method

### 1.1 On-shell superspace

For a null momentum p let λ = (λ¹, λ²) span ker(p̸), normalized by p̸ = (λ¹λ²ᵀ − λ²λ¹ᵀ)Ω, with Ω the symplectic
form on spinors. The sixteen states of the multiplet are the components of an odd superfield Φ(z, η), cubic in a
commuting little-group doublet z and polynomial in a Grassmann doublet η: the η⁰ and η² parts are the two
gravitini, the η¹ part contains the graviton (five states) and the vector (three). The eight supercharges act as

$$Q^1_A = \sum_i \lambda_{iA}^{a}\,\eta_{ia}, \qquad Q^2_A = \sum_i \lambda_{iA}^{a}\,\epsilon_{ab}\,\frac{\partial}{\partial \eta_{ib}},$$

and anticommute to the total momentum. With constant commuting ghosts ε₁, ε₂ the differential is
Q = ε₁·Q¹ + ε₂·Q², and Q² = 0 on momentum conservation.

A wave with generating spinor ζ has $u(\zeta) = \lambda^a\zeta_a$, field strength $F(u) = u^T\Omega\gamma_{\mu\nu}u = p\wedge\epsilon(\zeta)$, graviton wave
ε(ζ)⊗ε(ζ), gravitino wave ε(ζ)⊗u(ζ). The spinor degree D of a tensor is twice its momentum degree, a normalized
fermion end counting one half, as in the order-three paper.

### 1.2 Two regimes

*Three points.* The Lorentz group with dilatations acts transitively on three-point kinematics, so a covariant
three-point function of given degree is a vector, at one configuration in L, annihilated by the stabilizer of the
configuration (a boost and three nilpotent generators). This is finite linear algebra over Q. No polynomiality is
assumed.

*Four points.* A local tensor built from linearized curvatures and derivatives is an invariant polynomial in the
λ's. By the first fundamental theorems for Sp(4) and SL(2) it is a polynomial in complete contractions of
$u_i$, $\theta_i = \lambda_i\eta_i$, the momenta and the ghosts, and after the on-shell relations a finite list of generators
remains (`onshell4.py`). Spaces and ranks are computed by evaluation at random points.

The model reproduces a number known independently: the Bose-symmetric four-graviton contacts with eight
derivatives span a space of dimension 4 (script 41), equal to the number of independent quartic Weyl contractions
in D = 5 found with tensors in stage 1 (script 03 there) **[computed exact over $F_P$]**.

---

## 2. S1: conventions and free data

### 2.1 What is fixed

`inputs/conventions.json`, verified by `10_conventions.py` **[computed exact]**:

* Basis (l₁, l₂, l₁*, l₂*, e) with $G(l_i, l_j^*) = \delta_{ij}$, G(e, e) = 1; everything is rational in this basis. An
  orthonormal frame of signature (−,+,+,+,+) is given; its change of basis has determinant i.
* Spinors S = Λ•L*, $\gamma(l_i)$ = 2 × contraction with $l_i$, $\gamma(l_i^*) = e_i\wedge$, $\gamma(e) = (-1)^{\mathrm{degree}}$. Ω with $\Omega\gamma_\mu$ antisymmetric and $\Omega\gamma_{\mu\nu}$
  symmetric. The antisymmetrized product of the five gamma matrices is −1 times the ε symbol of this basis.
* ε: the symbol with ε₀₁₂₃₄ = +1 in the basis above. The Levi-Civita tensor of a Lorentzian frame is ι times this
  symbol with ι² = −1. The value ι² = −1 is not put in by hand: it is what supersymmetry of the classical cubic
  requires (§3.2).
* No reality condition is used. The symplectic-Majorana condition of a real form is not part of these inputs, and
  $SU(2)_R$ appears only through the doublets (Q¹, Q²) and (ε₁, ε₂).
* Normalization of the two-derivative action, from arXiv:2311.00679 eqs. (3.15) and (3.21) after eliminating the
  auxiliary fields ($W_{ab} = -f_{ab}$, D = 0 on shell):
  L₀ = ½R − (3/8) f² + (ι/8) ε v f f, with the standard sign of the curvature (the curvature of that paper is
  minus the standard one). With A = √3 v this is (1/2κ₅²)[R − ¼F² − (1/(12√3)) ε A F F] at κ₅² = 1.

`inputs/polarizations.json`, verified by `11_polarizations.py`: for h in L the three vector polarizations of
boost weight +1, 0, −1 (in L mod h, along e, in Ann(h)), as rational vectors, for the three reference momenta.
Graviton and gravitino waves follow from the generating functions of §1.1.

### 2.2 The BV content that is provided

The rigid part: constant supersymmetry ghosts acting on one-particle states through Q. The cubic vertices of S₀,
complete with fermions, as the supersymmetric three-point function F₂ in `three_point.json`. Its bosonic
components are normalized against the Lagrangian; the normalization of the fermionic components against a
gravitino kinetic term was not fixed.

### 2.3 What is not provided

The four-fermion terms and the antifield-quadratic term of S₀ **[not done]**. At the valences reached in this
stage they are not needed: the on-shell content of the antifield-quadratic term, the closure of the algebra on the
momentum, is built into Q. They are needed from the five-point classical identity on. Off-shell field-space
vertices (as opposed to on-shell functions) are not provided either; a project agent working with fields needs
the component action of arXiv:2311.00679 and its supplementary file.

---

## 3. Three points: structures and seeds (S2, number 3)

### 3.1 All three-point structures

`20_three_point_structures.py` **[computed exact]**:

| momentum degree | relative weight | covariant structures | supersymmetric | exchange of two legs | allowed |
|--|--|--|--|--|--|
| 1 | −1 | 1 | 0 | | |
| 2 | 0 | 29 | 1 | −1 | yes: classical cubic |
| 3 | 1 | 32 | 1 | +1 | no |
| 4 | 2 | 31 | 1 | −1 | yes: seed of S₁ |
| 5 | 3 | 16 | 1 | +1 | no |
| 6 | 4 | 1 | 0 | | |
| 7, 8, 9 | 5, 6, 7 | 0 | 0 | | |

Three identical odd superfields require total antisymmetry, eigenvalue −1. Consequences:

* The classical cubic and the seed of S₁ are each unique.
* A single multiplet has no supersymmetric cubic coupling of weight 1 or 3. The parity lemma of stage 1 covered
  densities with a bosonic part; this covers everything at valence 3.
* There is no cubic structure of weight 4, 5 or 6. So S₂, any H₂, and S₃ have no cubic part.

### 3.2 The seeds against supersymmetry

The on-shell bosonic terms of S₁ with three-point content, from eq. (5.7) of arXiv:2311.00679 at the lowest-order
values of the auxiliary fields:

$$L_1 = -\tfrac14 R_{abcd}R^{abcd} - \tfrac{\iota}{8}\,\epsilon^{abcde} v_a R_{bc}{}^{fg} R_{de\,fg} - \tfrac38 R^{abcd} f_{ab} f_{cd} + \tfrac34 D_a f_{bc}\, D^a f^{bc} + \ldots$$

The dots are Ricci-type terms, terms proportional to the lowest-order field equations, and terms of valence four
or more. Their cubic vertices were evaluated on plane waves (`pert.py`) and compared with the components of F₂
and F₄ at random polarizations (`21_three_point_seeds.py`) **[computed exact]**:

| Check | Result |
|---|---|
| every vertex is proportional to its component, as a function of the polarizations | constant ratios; same for the ordering (h, A, A) |
| A∧F∧F coefficient: supersymmetry requires (coefficient)² = −1/64 in units of the symbol | the action has ι/8: pass |
| mixed Chern–Simons term: supersymmetry requires −ι/8 given +ι/8 for A∧F∧F and −¼ for Riem² | the action has −ι/8: pass |
| A A h seed: supersymmetry requires −153664 in the units of the script | −(3/8)ρ(R f f) + (3/4)ρ(Df Df) = −153664: pass |
| same with the opposite curvature sign in R f f | −460992: fails, so the check is sensitive to this sign |
| Ricci-type vertices | vanish |
| Df Df against R f f at three points | equal |
| A h h vertex against the formula of script 05 (stage 1) | 4 × that formula |

So the three-point content of S₁, as obtained by first-order elimination from arXiv:2311.00679 with the
conventions stated, is exactly the supersymmetric seed. This is cheap number 3.

What "with fermions and modified transformation rules" means at this valence: the fermionic components of the
seed are in F₄. On shell, the supersymmetry transformations at three points are the undeformed Q; a first-order
correction of the transformation rules linear in fields vanishes on shell, and its part quadratic in fields
enters only at four points through exchanges.

### 3.3 Comparison with arXiv:2201.04690

I read that paper through a text extraction, not from the PDF. Its eqs. (1.7), (2.39) and (2.40), as extracted:
L = R − ¼F² − (1/(12√3)) ε F F A, and the four-derivative invariant
c₁[R²-type − ½ C F F + (1/8)F⁴ + (1/(2√3)) ε R R A].

* Magnitudes of both Chern–Simons coefficients: agree (after A = √3 v and an overall factor 2).
* The C F F term relative to Riem²: agrees in sign and size. At three points −(3/8) R f f + (3/4) Df Df equals
  +(3/8) R f f, which is −½ in units where Riem² has coefficient +1.
* The relative sign of the two Chern–Simons terms: differs. With one ε convention for both terms, supersymmetry
  requires the mixed term and the A∧F∧F term to have the same sign when Riem² and R have opposite-sign
  coefficients as in arXiv:2311.00679, which translates to equal signs of a and c₅ for c₁ > 0 there; the
  extracted formulas have opposite signs.

That paper states no convention for ε and uses both index positions in intermediate formulas, and it remarks
itself that the sign of ε contractions depends on the signature. I record this as a point to settle from the PDF,
not as an error of either paper. For the project, the relative sign should be taken from `three_point.json` or
from arXiv:2311.00679.

The F⁴ and (F²)² terms are four-point data and were not checked **[not done]**.

---

## 4. Ward cohomology at four points (S4, number 1)

### 4.1 Definition and premises

$C^g(D)$: totally antisymmetric invariant polynomials in $(\lambda_i, z_i, \eta_i)$, cubic in each $z_i$, of degree g in the
ghosts and of spinor degree D. Q maps $C^g(D)$ to $C^{g+1}(D+1)$. H⁰(D) is the space of supersymmetric local contacts
of momentum degree D/2. H¹ is the space of Ward-closed tensors with one supersymmetry ghost modulo variations of
contacts. It is the five-dimensional analogue of the group of Proposition 6.1 of paper 3.

Premises:

* **(M1)** curvature-built tensors only. Structures with an undifferentiated potential (Chern–Simons type) are
  outside. At three points this premise is not used.
* **(M2)** rigid supersymmetry with constant ghosts. Components with diffeomorphism, Lorentz or U(1) ghosts, and
  antifield-dependent components, are not classified. This is the restriction of Proposition 6.1 as well.
* **(M3)** the comparison of this group with the local BV cohomology at ghost number one is assumed, as the free
  stationary comparison is in paper 3. I did not derive it.
* **(M4)** R-charge. The complex splits by R-charge r (twice the $SU(2)_R$ weight). Sectors of odd r are empty at
  even degree. Every representation of integer spin has a vector with r = 0, so the sector r = 0 sees all of the
  cohomology; a vanishing result there is a vanishing result. The sector r = 2 is computed in addition to separate
  singlets from non-singlets.

### 4.2 Results

`40_ward_cohomology.py` **[computed exact over $F_P$]**. Four fields, R-neutral sector:

| momentum degree | relative weight | dim C⁰ | dim C¹ | rank Q on C⁰ | rank Q on C¹ | H⁰ | H¹ |
|--|--|--|--|--|--|--|--|
| 4 | 2 | 2 | 6 | 2 | 4 | 0 | 0 |
| 5 | 3 | 4 | 50 | 4 | 46 | 0 | 0 |
| 6 | 4 | 26 | 162 | 26 | 136 | 0 | 0 |
| 7 | 5 | 36 | 322 | 36 | 286 | 0 | 0 |
| 8 | 6 | 87 | 508 | 84 | 424 | 3 | 0 |
| 9 | 7 | 91 | 702 | 91 | 611 | 0 | 0 |

The last row is beyond the brief and was run with one seed.

At momentum degree 3 (weight 1) there is no four-point polynomial tensor at all: each leg carries at least two
spinors.

In the sector of R-charge 2 the pairs (dim C⁰, dim C¹) are (0, 3), (4, 29), (6, 95), (25, 186), (22, 294) for
weights 2 to 6, and H⁰ = H¹ = 0 in every case. So the three contacts at weight six are $SU(2)_R$ singlets, and H¹
vanishes in both sectors. The weight-six row was reproduced with a second seed.

`42_weight_six_contacts.py`: the four-graviton components of the three contacts are linearly independent and lie
in the four-dimensional space of Bose-symmetric four-graviton contacts with eight derivatives of script 41. The
four-graviton components of all of C⁰ span exactly that four-dimensional space, which ties the superfield
enumeration to the independent count **[computed exact over $F_P$]**.

Internal checks in every run: each monomial list is homogeneous under rescaling of the spinors; Q² = 0 on the
bases; Q(C⁰) lies in the span of the enumerated C¹; all ranks are stable under doubling the number of points.

Two errors of mine were caught by these checks and are fixed in the scripts delivered.

* An earlier sampling criterion stopped before the ranks were stable.
* The monomial enumeration counted a Mandelstam invariant as one momentum instead of two, so the enumerated
  spaces mixed degrees. At weights 3 to 5 this changed the dimensions but not the verdicts. At weight six it made
  Q(C⁰) leave the enumerated C¹ by one dimension, with two seeds, and that is how it was found. The homogeneity
  check was added afterwards; it rejects the old lists. Scripts 20, 21 and 41 do not use this enumeration with
  Mandelstam factors and are not affected.

Three fields: there is no tensor with one supersymmetry ghost at weight six at all. Three legs carry total fibre
weight at most 6 and the ghost at most 1, and a tensor of spinor degree 17 needs 17/2 (script 20 counts the
monomials: none from degree 15 on). The candidate space vanishes there without any premise **[computed exact]**.

### 4.3 Reading

* *Weight 6, four fields, H¹ = 0.* Every Ward-closed tensor with one supersymmetry ghost and four fields is the
  variation of a contact. Within (M1)–(M3), a read with one supersymmetry ghost at four fields has no candidate
  to detect. This is the same situation as at four, five and six fields in 11D (Proposition 6.1 of paper 3). The
  lowest valence at which the candidate space can be nonzero is five.
* *Weight 6, four fields, H⁰ = 3.* There are three supersymmetric quartic contacts with eight derivatives. Of the
  four quartic Weyl contractions, a three-dimensional subspace has a supersymmetric completion at four points;
  a one-dimensional quotient does not.
* *Weights 2 to 5.* H⁰ = 0: there is no supersymmetric four-point contact below degree 8. In particular the
  four-point part of S₁ has no freedom, there is no four-point H₂, and there is no four-point coupling of weight 3
  or 5. H¹ = 0: the Ward identities at these weights can always be solved at four points, so the four-point parts
  of S₁ and S₂ exist, given their cubic seeds. Both statements are within (M1)–(M3).
* *Why degree 8 is the first degree with invariants.* A contact of the form δ⁴(Q¹)·f needs f of spinor degree at
  least 12 (three u's per leg), hence D ≥ 16. The computed H⁰ at lower degrees is consistent with all
  four-point invariants being of this form; I did not test whether the three contacts at degree 8 are of this
  form.

---

## 5. The detector (S5, number 2)

### 5.1 The construction of the order-three paper

Its §2.1 and appendix A.1–A.3, in the notation there: on the plane, a component of fibre weight w and degree d
scales as $t^{(d-w)/2}$; the six negative-weight charges that are independent on two legs cost 7 units, so the
extremal weight at m legs is 3m − 7; a residue on a proper channel has weight at most 3(m+2) − 14 = 3m − 8 and
cannot reach it; the extremal coefficient is therefore polynomial, of dual degree 3(j − (m−3)/2), nonzero only up
to m = 2j + 3 and constant there. This produces exactly one tensor $T_j$ per order, at 3, 5, 7, 9 legs, and the
ten-leg identity P = DT.

### 5.2 The same construction in five dimensions

`50_ceiling.py` **[computed exact]**, with the one-leg weights read off the superfield:

| | D = 11 | D = 5 |
|---|---|---|
| maximal one-leg weight; top space | 3; dimension 8 | 2; dimension 1 |
| charges by exterior degree: weights | 3, 2, 1, 0, −1, −2 | 3/2, 1/2, −1/2 |
| negative-weight charges independent on two legs; cost | 6; 7 | 2; 1 |
| ceiling at m legs | 3m − 7 | 2m − 1 |
| bound on a channel residue | 3m − 8 | 2m + 2 |
| extremal coefficient | polynomial | has poles |
| balance $d_j$ = ceiling | m = 2j + 3 | no solution (2 + 2j is even, 2m − 1 odd) |
| contacts of order j visible on the plane | one valence | j = 1: m = 3, 4; j = 2: m = 4, 5, 6; j = 3: m = 5, …, 8 |

The ceiling 2m − 1 is confirmed at m = 3 by §3.1: the supersymmetric structure of highest weight has weight 5,
and a covariant structure of weight 6 exists that is not supersymmetric.

So the three steps that define D in 11D fail one after the other in 5D: no pole-free extremal coefficient, no
single valence per order, no closed identity among finitely many extremal tensors. **dim Ann(im D₅) in the
paper's definition does not exist.** This is not a matter of missing project code.

### 5.3 What replaces it

The full Ward identity at lowest valence, not projected to the plane. At order three:

* three fields: nothing (no structure, §3.1);
* four fields: no exchange graph has total order three, because S₂ and S₃ have no cubic part. The identity says
  only that the four-point part of S₃ is a supersymmetric contact, an element of the three-dimensional H⁰ at
  degree 8;
* five fields: the first identity with a source. The source is Q applied to the sum of the S₁S₁S₁ and S₁S₂
  exchanges; the unknowns are the five-point contact of S₃ and the attachment of its four-point part to the
  classical cubic. The space in which the obstruction lives is H¹ at five fields and degree 8, modulo the image
  of the four-point freedom.

In this formulation the analogue of "dim Ann(im D₅)" is the dimension of that quotient. It is the same kind of
number as number 1, one valence higher. It was not computed **[not done]**. What is missing is specific: the
generator list of `onshell4.py` is written for four legs (one independent interior momentum per chain, two
Mandelstam invariants). At five legs chains carry up to three ordered interior momenta, there are five Mandelstam
invariants, and the antisymmetrization runs over 120 permutations. The evaluation and rank code is independent of
the number of legs. I estimate the five-point complex at degree 8 to be several times the size of the four-point
one and feasible on one machine; this is a forecast, not a measurement.

---

## 6. The classical certificate (S3)

Asked: S₂ and S₃ at lowest valence by auxiliary elimination, and sS₃ + (S₁, S₂) = 0 verified exactly.

Not obtained. The elimination was carried out to first order in the bosonic sector only (§3.2). A second- and
third-order elimination needs the off-shell action with its auxiliary and compensator fields as propagating
variables in exchange graphs, and for the supersymmetry identity its fermionic terms; those are in the
supplementary part of arXiv:2311.00679 and were not transcribed.

What is established instead, in on-shell form and within (M1)–(M3):

| Order | Valence | Statement | Status |
|--|--|--------------------------------------|--------------|
| 1 | 3 | the seed of S₁ is unique and equals the reduction of the off-shell invariant | computed exact |
| 1 | 4 | given the seed, the four-point part of S₁ exists and is unique (H¹ = H⁰ = 0 at degree 4) | computed exact over $F_P$ |
| 2 | 3 | S₂ has no cubic part | computed exact |
| 2 | 4 | the four-point Ward identity with the S₁S₁ exchange as source can be solved, and its solution is unique (H¹ = H⁰ = 0 at degree 6) | computed exact over $F_P$ |
| 3 | 3, 4 | no source; the four-point part of S₃ is a free element of H⁰ at degree 8, which has dimension 3 | computed exact over $F_P$ |
| 3 | 5 | first identity with content | not done |

The rows at order 2 are an existence statement, not a construction: I did not compute the S₁S₁ exchange or the
contact that completes it. They do carry one piece of information beyond stage 1. There the open caveat was a
second-order term H₂ without off-shell origin. Such a term has no part at valence 3 or 4, so on the branch
question the first place it can enter is five fields at second order and, through (S₁, H₂), six fields at third
order.

The largest exact sub-sector with a nontrivial check, in the sense of the brief, is therefore: valence three, all
species, first order, where four independent sign-level relations were tested and hold (§3.2). At orders two and
three nothing was tested against an explicit elimination.

---

## 7. Corrections to my stage-1 report

1. *§2.4, valence.* I wrote that O₅ starts at four physical fields plus a ghost, and that the same arithmetic gives
   seven fields in 11D. The arithmetic assumed that S₂ starts at valence 2·(valence of S₁) − 2. In 11D S₂ has a
   four-point part (the order-three paper, §1), so the comparison with Proposition 6.1 of paper 3 was a
   coincidence. In 5D the correct statement is §5.3: the order-three identity has no source at four fields and
   first has one at five.
2. *§2.4, detector.* I described the counterpart of the detector as a residue identity on the isotropic 2-plane
   at five to seven particles, power unknown. By §5.2 there is no such identity of the 11D type. Script 05 of
   stage 1 remains correct as a statement about the seed.
3. *§1.2, proviso.* The statement "purely fermionic invariants of weight 1 or 3: not done" is now settled at
   valences 3 and 4 (§3.1, §4.2). Higher valences remain open.
4. *§4.3, power of the two-loop null test.* The condition "the candidate space must be nonzero at the valences
   reached" now has a number: the candidate space is zero at three and four fields, within (M1)–(M3). The first
   valence at which it can be nonzero is five; not computed.

---

## 8. For a project-side agent

* Import `inputs/conventions.json`, `polarizations.json`, `three_point.json`. The three-point functions are
  dictionaries from monomials in (z, η) to rationals at the reference configuration; the normalization block gives
  the constants that convert components into Lagrangian vertices.
* Fix the relative sign of the two Chern–Simons terms from these files (§3.3).
* The next computation is the five-point Ward complex at degree 8 (§5.3): first its H¹, then the class of the
  order-three source. That is the five-dimensional classical control in its correct form.
* For the two-loop null test: a read with one supersymmetry ghost has no candidate at three or four fields
  (number 1). Whether it has one at five fields is the same computation as the previous item.

---

## 9. Status of the statements

| Statement | Status |
|---|---|
| conventions, spinors, polarizations | computed exact |
| unique supersymmetric cubic at degrees 2 and 4; none allowed at 3, 5; none at 6, 7, 8 | computed exact |
| normalization and sign of A∧F∧F; ι² = −1 | computed exact |
| seeds of S₁ from arXiv:2311.00679 are supersymmetric | computed exact |
| relative Chern–Simons sign in arXiv:2201.04690 | read from a text extraction; to be settled from the PDF |
| four-graviton contacts with eight derivatives: 4 | computed exact over $F_P$ |
| four-point H⁰, H¹ at weights 2 to 6, R-charge sectors 0 and 2 | computed exact over $F_P$; premises (M1)–(M4) |
| three supersymmetric quartic contacts at weight six; graviton parts of rank 3 inside the 4 Weyl⁴ structures | computed exact over $F_P$ |
| identification of H¹ with local BV cohomology | assumptions (M3) |
| Chern–Simons-type and bosonic-ghost sectors of the candidate space | not done |
| ceiling 2m − 1, residue bound 2m + 2, no balance | computed exact; ceiling argument transcribed from the order-three paper |
| five-point complex; class of the order-three source | not done |
| S₁ at valences 4, 5 as explicit vertices | not done |
| four-fermion and antifield-quadratic terms of S₀ | not done |
| S₂, S₃ by auxiliary elimination | not done |
| fermionic normalization against a gravitino kinetic term | not done |

## 10. Literature used

| Reference | Used for | Part read |
|---|---|---|
| arXiv:2311.00679 (PDF supplied) | conventions (§2.1.2, appendix C), two-derivative actions (3.15), (3.21), Weyl-squared action (5.2), (5.7), (5.8) | §§2.1.2, 3, 5.1, appendix C; the supplementary pages with fermionic terms were not used |
| order-three paper (PDF supplied) | detector, ceiling, balance, low-weight classification | all |
| arXiv:2201.04690 | on-shell four-derivative action, eqs. (1.7), (2.39), (2.40) | text extraction only |
| paper 3 (from the first brief) | Proposition 6.1 | §6.1 |
