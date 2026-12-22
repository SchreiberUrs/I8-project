> **Editorial note (release, 17 November 2026).** Exploratory research note, preserved as written by the producing agent (brief: `BRIEF-moyal.md`). Not independently audited and not load-bearing for any theorem in the release; see claim `X-moyal-detection` in `../../CLAIMS.yaml`. The central certificate was replayed by Claude with `verify_detector.py` (passes). Editorial caveat: given the exact ranks, any lower linear form vanishing on the one-dimensional kernel is detectable by such a functional; reading the coefficient a13 (and hence 3/10) is a geometrically natural normalization, not a derivation that 3/10 causes the obstruction. In `moyal-exact.zip` the private machine path in `input-provenance.json` and the default of `research_setup.py --release` were replaced by release-relative paths; input hashes are unchanged.

# Moyal structure and the third-order obstruction

**Verdict (17 November 2026).** The exact data admit a structurally normalized link between 3/10 and the off-plane obstruction: on the fourteen-dimensional trial lower graph space, a functional on the third-order attachment cokernel pulls back precisely to the second Moyal coefficient. Its physical value is 3/10, and it kills all 430 admissible upper directions. The same read is the defect lost by averaging a directed solution over outputs. This gives a certificate-backed proposition and a relative ternary-obstruction interpretation. A short representation-theoretic construction of the detector remains open. The result extracts new information from the existing certificates; it is not an independent replacement for their universal domain theorem. Several proposed explanations are refuted precisely below, including a missing degree-six invariant lift and an ordinary Poisson-graph identity.

## M1. Algebraic structure and scope

Work over the rationals with a fixed volume on a five-dimensional space L. J denotes the completed graded space of positive, conserved, SL(L)-invariant, graded cyclic joint currents, killed by all ten reduced constant two-form charges. On one-leg polynomial symbols positivity uses m E plus m^2 O, where E=ker(R tensor L* -> R), O=(R tensor L)/Rh. Independent tensor symbols are divided by all five total momenta. The exceptional five-leg seed uses its separately calibrated affine-horizontality statement; the general positive comparison must not be asserted at every small arity.

The bracket is signed sewing with the opposite-momentum odd kinetic pairing and external unshuffles. The differential is the classical cubic attachment delta_corr=[V0,-]. On an invariant independent lift f0 with q_I f0=sum_a partial_a J_I^a, it is represented by

    delta_corr f = pi(delta_+ f0 - Alt sum_(a,I) (partial_a beta^I) J_I^a).

The first-jet current correction is essential. The zero unary differential on physical external states is a different object. The classical master equation and graded Jacobi give a differential graded Lie algebra after the conventional suspension. For V(beta)=sum_(n>=1) beta^n V_n its Maurer-Cartan equation is

    delta_corr V_n + (1/2) sum_(i+j=n, i,j>0) [V_i,V_j] = 0.

Here V_n has cyclic arity 2n+3 and stripped engineering degree 6n-1. At n=3 the source is [V1,V2], at ten legs, and the unknown upper is a nine-leg current.

On the strict family split coordinates into y1,y2,z1,z2,z3; retain plane Hamiltonian vectors and transverse linear flux Gamma_C=i_(Cz) Omega_z, tr C=0. The rooted balanced operation with two hard Hamiltonians and 2n divided identical flux insertions has coefficient

    p_n(C) det(k,l)^(2n+1),
    p_0=1, p_1=-tr(C^2)/2,
    p_n=(6 p_1)^n/(2n+1)!.

This is the normalized commutator of the plane mode product with multiplier exp(t det(k,l)), t^2=6 beta p1. It gives p2=3 p1^2/10 and p3=3 p1^3/70. The exponential is associative because the determinant is bilinear. Restricted rooted insertions close on plane Hamiltonians; this fact, including the exclusion of an intermediate plane-form contribution, is needed before scalar Jacobi can be used. The Moyal expression specifies a restriction/section of currents; it is not an independently constructed star product on all physical fields or a right inverse to restriction as a dg Lie map.

The scalar E(5,10)-relative CE comparison has source bidegree D=2n+9, w=10n-15, hence w-5D=-60. The high-order comparison and strict-vanishing results have explicit range and compatible-branch hypotheses. In particular, the uniform theorem for n>=9 cannot simply be applied at n=3. The order-three strict-plane check is supplied separately by the actual lower graph and upper word contractions.

Here E(5,10) is the formal field-strength Lie superalgebra: its even part consists of divergence-free vector fields on the five-disk and its odd part of closed two-forms. The brackets are the vector-field bracket, Lie derivative, and wedge of two forms followed by volume duality. The scalar cochains are continuous polynomial cochains relative to the traceless linear vector fields sl5. This Lie superalgebra, its scalar relative CE complex, the positive current dg Lie algebra J, and the minimal on-shell state space are distinct objects. In particular a theorem about binary deformations of E(5,10) cannot be applied directly to V1, whose rooted operation has four inputs.

## M2. Exact tests and candidate ledger

### Baseline replay

The public order-three-code/replay.py core command was run with assertions enabled and bytecode disabled, using an external scratch directory. It passed. It reconstructed 419+11 exact upper annihilations and the lower contraction with residue 950 modulo 1009 and signed-decimal SHA-256 c406634df10698e96a124fabbbd43597836eec2ec05fb922325782b814a839b1. The unrestricted three-graph combination instead pairs to 654 modulo 1009. The replay also regenerated the strict-plane polynomial controls and soft-output momentum ranks 4,6,8. These are finite checks of the supplied certificates, not independent proofs of their universal domain bounds.

The strict-plane source and attachment cancel for C diagonals (1,-1,0), (1,1,-2), (1,2,-3): respectively (+2808,-2808), (+75816,-75816), (+963144,-963144) at determinant triple (2,3,5). Increasing p3 alone by one gives residual -65520. The second-order physical controls have mixed values (-37,-16,18) and opposing classical values (37,16,-18). The physical replay has now passed: 360 spin cancellations, all 1,299 lower Ward equations and the 1,179-minor, 17,136 gauge/mass reads across 102 charts, 262 reconstructed mixed-source entries and 206,194 classical attachment entries. The kernel replay also passed: upper bound 430, affine-defect bound 1383, all 428 raw-volume plane checks and saturation of the 430-dimensional space.

The native cold replay subsequently rebuilt all 176,080 daughter evaluations, the specified polynomial perturbation control and both 262-by-787 attachment tables from the published C# sources. It passed. Compilation required a sandbox escalation to create a temporary executable in private scratch; no public file was changed. The archived cyclic-transfer replay also passed, reproducing the unit seed, the marked -1152 read, the 35-insertion vector (0,-240,96,-96,192), the zero-versus-one pairing defect, and the classical associator 1/4. Small independent formulas in structural_controls.py reproduce the unit flux-free seed and associator.

For an independent first-order check, the flux-free four-vector determinant operation satisfies its adjoint CE cocycle equation symbolically at five independent momenta. The calculation uses all twenty independent transverse polarization variables and cancels 1,080 expanded terms in five output components. Relative GL5 covariance and polynomial continuation extend this identity from basis momenta to arbitrary momenta. Twenty integer fixtures also vanish, with all fifteen CE terms nonzero in the first fixture. This checks the all-vector block only; the mixed-sector identities still use the published calibration. Thus the tests preserve the order-one and order-two cancellations, rather than mistaking an earlier normalization error for the cubic obstruction.

### Candidate ledger

1. **Scalar third-order Jacobi failure.** Refuted by the nonzero cancelling strict-plane terms and the polynomial identity. It predicts failure where the data give zero. This remains false even though an incorrectly chosen p3 can produce a residual.
2. **A missing lift for the new transverse invariant at degree six.** Refuted. Write t2=tr(C^2), t3=tr(C^3). Independent cycle contraction of all 1,394 upper words gives two nonzero rows: word 1103 contributes -4320 t2^3 and word 1393 contributes 2160 t2^3+2880 t3^2, before the divided-flux normalization. The eleven admissible lifts have section matrix with entry -3 in row t2^3/column 0, entry 4 in row t3^2/column 10, and every other entry zero. Its exact minor is -12. Thus both scalar invariants lift; neither is excluded by positivity or jointness. The elected reference has section -3 t2^3/560 and zero t3^2. All 4,182 comparisons of cycle contractions with the released component-index sums agree. Strict Jacobi forces the extra coefficient to zero, while the full off-plane separator kills both lift directions independently. This refutes a missing-invariant-lift explanation. A more intricate interaction involving that invariant is not excluded merely by this test.
3. **Ordinary associative/A-infinity product on minimal physical states.** Already refuted in the archived 20261116T065729Z handoff: locality, equivariance and transversality force the vector product to half the classical bracket, with associator e4/4. Since m1=0, an m3 cannot repair this associator on cohomology. This fails at the classical level and therefore does not explain why the actual Lie deformation first fails at order three. A larger or derived comparison is not ruled out by that test.
4. **Curvature-dependent scalar Moyal formula for the entire current.** Already refuted at first order: it misses the flux-free four-vector determinant block, with unit nonzero output on the coordinate fixture. The archived mixed transverse-form test also gives +1 where the scalar construction loses that component. This does not explain third-order timing.
5. **Failure of extension across output choices.** Supported, with a new normalized read in M3. The cyclic upper space has dimension 430 and attachment rank 230 on the chosen 262-row projection; the marked upper space has dimension 3813 and full attachment rank 262. The latter admits a rational source solution. The additional soft-output Einstein identity forces agreement under change of root and reinstates the cyclic obstruction. The detector below reads exactly 3/10 on the discarded component. Its intrinsic construction remains open.
6. **The four-term lower kernel is an ordinary Poisson identity.** Refuted, including the version modulo total divergences. Let B_g(Pi,f) be the differential operator encoded by a four-bivector arrow word g: each source vertex supplies Pi^{a_i b_i}, and its two arrow labels direct the corresponding derivatives to another Pi or to the tester f (label 4). The quotient kernel is K=2B_g2-2B_g3-2B_g7+B_g8 in the fourteen-column numbering. After moving both tester derivatives by integration by parts, its adjoint on 1 is B_B-B_A, where the no-tester words are A=(1,2,0,3,1,3,0,2) and B=(1,2,0,3,0,3,1,2). Take Euler fields E_i=x_i partial_i and

       Pi=(E0-E2) wedge (E3-E1).

   Both factors commute and have divergence zero, so Pi is a rank-two divergence-free Poisson bivector. Exact contraction gives B_A=16 and B_B=40; hence K^*(1)=24. A second calculation of the unreduced integration-by-parts sum gives the same 24. Thus the kernel is not a consequence of the ordinary Poisson/Jacobi identity, even in the quotient by total divergences. This is a test of the literal graph polynomial, not an alternative physical I8 current. Its sewn image nevertheless has an explicit 220-column relative-upper primitive in the 262-row projection. That projected boundary equality does not prove a global current identity.
7. **Plane coefficients alone force a cubic obstruction.** Refuted as a general algebraic inference. For each rational c, take a graded Lie algebra with x,y in degree one, u,z in degree two, dy=u, [x,x]=-2u, [x,y]=cz, all other differentials/brackets zero. Give x,y,u,z deformation weights 1,2,2,3. All dg Lie identities hold. The series beta x+beta^2 y has zero first and second residual and third residual c beta^3 z, which is not a boundary when c is nonzero. All these models have the same quotient by z; they can be placed beside the same strict-plane Moyal model by direct sum. Thus the same plane recursion and the same lower equations admit either outcome without additional off-plane information. These are abstract countermodels, not physical extensions of I8. The proposition below supplies the additional information for the actual data.
8. **A universal nonuniform weighting of output positions repairs the directed extension.** Refuted on the 72-word marked packet. The 72-by-9 matrix of detector values on individual marked roles has exact rank eight and kernel Q(1,1,1,1,1,1,1,1,1). Consequently equal averaging is the only constant weighting that kills the detector on all these words. This tests constant weights only, not arbitrary word-dependent homotopies or a larger derived domain.

### Independent Jacobi equations

Set Delta=xyz(x-y)(x-z)(y-z) and Q=3(x^2+y^2+z^2)-2(xy+xz+yz). Direct integer polynomial expansion gives the order-two and order-three scalar Jacobi coefficients

    J2 = Delta (10 p2 - 3 p1^2),
    J3 = Delta Q (7 p3 - p1 p2).

Order zero and order one vanish identically. Consequently p2=3 p1^2/10 and p3=p1 p2/7, with no third-order scalar failure. For a general degree-six invariant p3=A t2^3+B t3^2, the forced values are A=-3/560, B=0. The invariant polynomial calculation uses Newton identities tr C^4=t2^2/2 and tr C^6=t2^3/4+t3^2/3, and does not infer polynomial equality from three samples.

## M3. A coefficient-detection proposition

**Proposition (finite off-plane detection of the second Moyal coefficient).** Use the public positive joint cyclic upper domain, normalized classical and first-order currents, and the fourteen lower graph coordinates in the ordered basis W2.cols of the seven-current packet. Let T(a) have coefficient vector a=(a0,...,a13). In the eight-form ten-leg projection its mixed sewing is P(a)=-(1/2)Ua, where U is the 262-by-14 integer polarized graph matrix. Its strict-plane coefficient is p2(C)=a13 (tr C^2)^2. There is a rational functional F on the 262 tests such that

    F D(J3)=0,                  F P(a)=4 a13.

In particular the normalized physical lower current has a13=3/40 and F P=3/10. Any third-order extension in the stated upper domain would require a13=0. This contradicts the nonzero second Moyal coefficient for the initialized seed.

**Proof from exact data.** Let L be the 42-by-262 primitive annihilator matrix for the 419 relative upper columns B, and V the eleven upper attachment columns. Rational row reduction gives

    rank(LU)=13, rank(LV)=10, rank([LU LV])=23,
    ker(LU)=Q (0,0,2,-2,0,0,0,-2,1,0,0,0,0,0).

The first equality and kernel were recomputed directly, as were all three ranks. Thus the lower and lifted-upper images in the 42-dimensional relative quotient are disjoint. The linear form a13 vanishes on the displayed kernel. It therefore descends to Im(LU), and extends by zero on Im(LV). Extend it linearly to the whole 42-dimensional space to obtain eta. Then ell=eta L satisfies ell U=e13^t, ell B=0 and ell V=0. Take F=-8 ell. Since P(a)=-Ua/2, the claimed equation follows.

The implementation solves a 23-by-23 rational submatrix and verifies the full 25-coordinate identity eta[LU LV]=(e13^t,0). It then checks ell against every one of the 419 raw integer upper columns. The eleven remaining zeros were separately reconstructed from the actual 1,394-word spin traces, the scalar offsets and the parent-to-binary transport, rather than assumed from the residual summary. The provided integer row has 243 nonzero entries and at most 722 decimal digits per coefficient; its rational scale and primitive weights are in moyal-detector.json. This is an exact certificate, not yet a short coordinate-free formula.

The full small presentation was also rebuilt: all 588 lower entries and all 462 upper entries agree with their raw constructions. A separate verifier using only Python's standard library checks the complete lower pullback, the 419+11 upper zeros and the physical value 3/10. It also reproduces the original residue and digest. Modular pivots are used only to select a square rational system in the generator; every final equality is checked in characteristic zero.

To identify its lower read, the fourteen graph basis elements have original graph indices

    0,1,2,3,4,5,7,8,9,12,13,14,17,18.

Only the last can survive four linear transverse fluxes: each of the four bivectors needs precisely one incoming derivative. Its arrow word is (3,4,2,4,1,4,0,4); the four soft targets form two 2-cycles, giving (tr C^2)^2. Every other graph fails the incoming-degree condition. The actual lower vector is

    (0,3/5,-1/10,1/10,0,1/5,0,-1/10,1/20,0,0,-1/5,0,3/40).

Its source agrees with -Ua/2 in every one of the 262 rows. Because p1=-tr C^2/2, the normalized second coefficient p2/p1^2 is 4a13. This proves that F's 3/10 is not an arbitrary rescaling of one nonzero number: the entire fourteen-direction pullback is the Moyal coefficient. The original published row is checked on the same source and still returns residue 950 modulo 1009 and its original signed-decimal digest.

**Interpretation and limits.** The off-plane mixed bracket detects a lower coefficient which strict-plane Jacobi requires to be nonzero; no allowed third-order upper current can absorb that detection. Strict-plane source restriction still vanishes after adding its Moyal attachment. F is an off-plane cokernel functional and cannot be computed by restricting the third-order residual to the strict plane. Its value on Im(P) is fixed by the natural lower coefficient; its extension to the whole finite target is nonunique. The construction imports the published universal 430-dimensional domain theorem and the physical identification of U. It does not replace those arguments with 262 evaluations, and it does not show that the full E(5,10)-relative group H^15 at weight 15 is nonzero.

The fourteen graph directions are trial coefficients, not fourteen independent physical seven-leg currents. The rank calculation allows any lower linear form vanishing on the displayed kernel to be detected in this way. The strict-plane restriction singles out a13 geometrically; the calculation does not make it the unique possible obstruction read. With a freely scaled first-order seed lambda and normalized classical coupling one, the uniquely calibrated second-order current scales as lambda^2 and this read scales as 3 lambda^3/10. No nonzero rescaling removes it.

### The same coefficient as a change-of-output defect

Let T_bullet be the published positive marked-word solution of the directed source equation, with 262 nonzero coefficients and an 862-digit common denominator. Using its 787 parent evaluations, I reconstructed its marked trace and the average S T_bullet over nine output positions. This checks 1,574 parent interpolation equalities and all 262 source equalities exactly. The new functional gives

    F D_+ T_bullet = F P = 3/10,
    F D_+ S T_bullet = 0,
    F D_+ (1-S) T_bullet = 3/10.

This explicitly identifies what the directed source solve loses when output symmetry is enforced. The outgoing soft-graviton identity in the paper forces (1-S)T=0 for a physically resolved extension. The combined functional on (P-D_+T,(1-S)T), namely F(P-D_+T)+F D_+(1-S)T, consequently has the same nonzero value. It is not enough to impose the directed source equation alone.

This was strengthened from the single source solution to all 72 marked words in the packet. For each word the nine role reads sum to zero, and together their row space is exactly the eight-dimensional sum-zero hyperplane. Its rational row-reduced basis is e_i-e_8 for i=0,...,7. Thus no single role or fixed nonuniform root weighting accounts for the defect universally on this packet. This is a finite marked-role statement, not a decomposition of the full 3813-dimensional domain.

### A relative Massey-product interpretation

Under the current dg Lie model of M1, put x=V1 and y=V2. Then dx=0, dy=-[x,x]/2, and the third obstruction is the class of [x,y]. The lower rank certificate bounds the seven-leg joint space by one dimension, and a nonzero second-order binary read shows that d is nonzero on that line. Thus there is no homogeneous lower-current indeterminacy in this balanced projection. The published domain theorem and F prove that the resulting third-order obstruction class is nonzero, while its Moyal section has a filling.

Equivalently, let h be the cohomology class of x. In a minimal L-infinity model with MC normalization sum l_r/r!, choose the comparison with F1(h)=x and F2(h,h)=2y. Since l2(h,h)=0, the cubic curvature equation gives l3(h,h,h)=6 class([x,y]). Hence the normalized read of l3 is 9/5 and its coefficient in the MC equation is 3/10. This states a nonzero ternary deformation operation invisible to the strict-plane restriction. Under this current dg Lie comparison, it rules out a grading-preserving formal comparison carrying the calibrated direction to a purely binary cohomology model through order three. It does not assert nonformality of the bare Lie superalgebra E(5,10), or identify its absolute scalar cohomology at low orders.

### Relative deformation interpretation and remaining search

For any strict section lift L3, the corrected residual R3=[V1,V2]+delta_corr L3 is closed and its strict-plane rooted read vanishes. If two section lifts differ by a section-zero current K3, their residuals differ by delta_corr K3. Thus the extension problem defines a relative obstruction class. This elementary statement uses the actual lower MC equations and the compatible restriction calculation; it does not assert that all kernels of restriction have been computed.

The published integer row annihilates the attachment of every admissible upper current, including all eleven independently varied restrictions. Consequently changing p3, adding the new degree-six transverse invariant through an admissible upper, or changing the chosen nine-leg reference cannot change this row's value on the lower source. A proposed mechanism must identify a restriction on the full off-plane lower sewing, not merely retune the third plane coefficient.

The completed tests identify a finite, structurally normalized coefficient detector and a precise relative ternary obstruction. What remains is a short invariant construction of the rank-13 lower cokernel map, or of the functional F, without the large sampled matrix. Neither ordinary Poisson identities nor the appearance of tr(C^3)^2 provides that construction. A statement that this is an origin-supported scalar E(5,10) class at (15,15) would require a low-arity comparison not supplied here.

### Literature comparisons considered, not imported as proofs

Kontsevich's formality theorem gives deformation quantization of finite-dimensional Poisson manifolds. It supplies no comparison from the constrained current dg Lie algebra here to the Hochschild deformation complex. The exact flux-free first-order mismatch is already an obstruction to simply substituting an ordinary scalar star product for the physical currents. Invoking that theorem therefore neither proves extension nor explains failure in this problem. [Deformation quantization of Poisson manifolds, I](https://arxiv.org/abs/q-alg/9709040).

Raghavendran, Saberi and Williams construct a central L-infinity extension of E(5,10) in their model of twisted eleven-dimensional supergravity. That is useful for distinguishing symmetry algebra and higher brackets, but supplies no map identifying the I8 current-level cubic obstruction above. [Twisted eleven-dimensional supergravity](https://arxiv.org/html/2111.03049), sections 2 and 3.

Chen, Ho and Takimi prove a no-go result for extending the reduced Moyal gauge symmetry to a specified Nambu-Poisson M5-brane setting. Its deformation domain is different: binary volume-preserving gauge symmetries and a dimensional-reduction map. The exact flux-free quaternary I8 block and its nonzero self-insertion prevent identifying our current recursion with that problem merely by analogy. The analogy is therefore not an explanation passing M2. [A No-Go Theorem for M5-brane Theory](https://arxiv.org/html/1001.3244v4), sections 3-5.

### Sources and reproducibility

All paths below are relative to the public read-only I8 release.

- 1-papers/src/order-three/{component,evidence,kernel,onshell,sewing,symbol}.tex.
- 2-evidence/provenance/collab/certificates/rank5-uniform-theorem.md.
- 2-evidence/provenance/collab/order2/AUDIT-rank5.md, especially section 4.
- 2-evidence/provenance/collab/handoffs/20261115T162152Z-codex-handoff.md and 20261116T065729Z-codex-uniform-cyclic-handoff.md.
- 2-evidence/order-three-code/README.md and replay.py; selected certificates extracted to private scratch only.

The accompanying moyal-exact packet contains the new generators, frozen rational certificates, an independent standard-library verifier, and a README with execution order. It does not duplicate or modify the public release. research_setup.py records SHA-256 hashes of the source archive and selected input members. New results can be checked with Python 3.11+; only the generators that perform rational matrix elimination or symbolic polynomial expansion additionally need python-flint 0.9.0 or sympy 1.14.0. verify_detector.py needs neither package.

### Research logistics

Started 17 November 2026, 21:48 Dubai / 17:48 UTC. This search closed at approximately 22:48 Dubai / 18:48 UTC with the M1-M3 note, a certificate-backed proposition, eight tested candidates, and a final handoff containing a Strategy reflection. The approximately eight-hour allocation was not exhausted; no two-hour handoff interval elapsed during this run. The outstanding short invariant proof is explicitly left open. No helper agents were used. Public I8 remained read-only.
