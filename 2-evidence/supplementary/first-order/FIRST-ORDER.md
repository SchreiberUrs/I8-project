> **Editorial note (release, 18 November 2026).** Supplementary report by a Codex agent (brief: `BRIEF-first-order.md`), preserved as written except for one removed local path. It gives a short, independent proof of first-order uniqueness at ℓ⁶ (already part of the audited claim O3-classification) and, in §F5, an exact five-point computation showing that the two R⁴ candidates of Hyakutake–Ogushi cannot both complete to supersymmetric deformations in 11D, with a control explaining why two invariants do exist in 10D IIA (soft dilaton). Not independently audited; see claim X-first-order-shift in `../../CLAIMS.yaml`. Copies of third-party papers and of release files used by the agent are not redistributed; their SHA-256 hashes are in `inputs/`, and the replay scripts skip absent copies. Both scripts were replayed in the release layout (pass).

# FIRST-ORDER

**Verdict: uniqueness proved, with exact finite certificates and the explicitly imported classical inputs below, in the project's ordinary local BV category.** Every first-order deformation of relative weight ell^6 is a scalar multiple of the initialized C wedge I8 / R^4 class, modulo ordinary local BV canonical transformation and a horizontal divergence. The four-point restriction is an isomorphism onto a one-dimensional space. Its kernel, consisting of classes whose first remaining action vertex has five or more fields, is zero. This does **not** establish rigidity of arbitrary nonvariational superspace constitutive laws or of the unrestricted spinorial-cohomology torsion class.

The brief's premise needs a scope clarification: the released claim `O3-classification`, order-three paper section 4 and its classification appendix, and `AUDIT-onshell-and-classification.md` B4 already assert this **variational** result. The separate open item `open-torsion-class` is stronger. This report isolates the ell^6 argument, supplies fresh exact checks, and avoids importing the fourteen-derivative rank computations into an inapplicable low-weight comparison. No error affecting a released mathematical claim was established. Public `I8/` was not modified; no helper agents were used.

## F1. Precise deformation problem

Let S0 be the full proper CJS BV solution, including local supersymmetry, the open gauge algebra, the three-form ghosts and both reducibility stages. Work over characteristic zero on a contractible flat-background chart with invertible frame. Use translation- and Lorentz-covariant local finite-jet functionals, completed in field/ghost/antifield valence, modulo horizontal divergences. The only fixed tensors are the metric, orientation and Clifford tensors; both spacetime parities are allowed. Fix the free kinetic units, the 44+84+128 asymptotic states and all 32 free supercharges. Field changes transport the gauge laws, antifields and every induced higher-valence term. Local frame-chart changes involving a Chern-Simons form are allowed with their Lorentz descent transported. Global flux lattices are outside this equivalence relation.

Write s0={S0,-}. A first-order solution S0+epsilon A, epsilon^2=0, has even gh(A)=0 and

    s0 A = 0 modulo d_H,
    A ~ A+s0 F+d_H J,        gh(F)=-1.

The desired space is H^{0,11}_loc(s0 | d_H) at density engineering weight 8. Equivalently, if the deformation dg Lie algebra assigns degree gh+1 to a functional, this is H^1 of that algebra. This is the first deformation cohomology meant by “H1” in the brief; it is not unshifted ghost-number-one anomaly cohomology.

Weights are [derivative]=1, [h]=[C]=0, [psi]=1/2; covariant F, gravitino curl and curvature weigh 1, 3/2, 2. A normalized external fermion contributes half a momentum degree. After the eleven-form shift the stationary total weight is **8-11=-3**, not the weight +3 of order two.

The lower-sector normalization used in the release has the following content. Positive-derivative linear densities are divergences. Covariant quadratic corrections are kinetic multiples with polynomial field-change representatives. For example, at relative weight six the bosonic transverse projectors are multiplied by (p^2)^3, cancelling their possible 1/p^2 factors; the fermionic trace lift can be written as Gamma_a[(slash p)^6 Gamma^b-(slash p)^5 p^b]. The unique maximal massless cubic is the degree-two CJS cubic, while the positive-degree scalar Mandelstam factors vanish on the complex conserved three-point shell. The project's ordinary Euler converse and positive-antighost induction remove the whole lower-valence BV terms, not just their amplitudes. These classical comparison inputs are recorded explicitly under Dependencies.

After this normalization let rho4 send [A] to its complete four-point contact, retaining every species. We prove

    H^{0,11}_loc(s0 | d_H)_{density 8} --rho4--> K K4

is an isomorphism. Existence and rho4([f])=lambda0 K4 with lambda0 != 0 are the initialized O1 input. F2 proves the target has dimension one; F3 proves the kernel vanishes.

## F2. Four fields and the characteristic coefficient

### The complete four-point Ward space

At a nonzero null momentum the supercharge pairing has rank 16 and the physical multiplet is the irreducible 256-dimensional graded Clifford module. At four generic conserved momenta the diagonal 32 charges form a maximal isotropic subspace in the direct sum of the four rank-16 Clifford spaces. Independence follows from the intersection of two slash kernels being zero when their momentum pairing is nonzero. The common annihilator in the tensor product is therefore a line. This is a statement about the full multiplet, including three-form and gravitino states.

Take K4 proportional to stu times the classical four-point tree, with the project's gravitational read Pol(t8 t8 R^4)/192 for R_i=A_i tensor A_i. Any polynomial Ward tensor is f(s,t)K4 on a dense open, with f rational; there is no eleven-dimensional orientation invariant of three independent momenta. It is essential to exclude a rational homogeneous degree-zero f.

Choose A_i=p_i wedge v_i, with a transverse null pair v_+,v_- satisfying v_+ dot v_-=2. For assignments ++--, +-+-, +--+, direct contraction gives respectively

    t8(A1,A2,A3,A4) = 16s^2, 16t^2, 16u^2,
    K4 = 32s^4, 32t^4, 32u^4,       u=-s-t.

The numerator is polynomial on these reads. A reduced denominator of f in K[s,t] must divide s^4 and t^4, hence is a unit. Equal degree eight then makes f constant. This proves the one-dimensional upper bound; the initialized invariant supplies a nonzero element. Using R_i=(1/2) A_i tensor A_i changes 32 to 2, consistently on every read.

Certificate C1 realizes one flavor on Lambda(K^4), of dimension 16. The four conserved Ward operators have stacked rank 15, so their joint kernel has dimension one. Eight flavors give the full result. The universal maximal-isotropic argument supplies the upper bound everywhere on the generic locus; the fixture is an exact verification, not a generic-rank guess. C2 verifies the t8 and K4 reads as identities in Q[s,t], not by floating-point sampling.

### Why C wedge I8 cannot be independently adjusted

Use the paper's vector trace convention

    X8 = tr R^4 - (1/4)(tr R^2)^2,
    f_ref has action body C wedge X8 - Kbar_11,
    A4(f_ref)=lambda0 K4,            lambda0 != 0.

Universal overall I8 factors are absorbed into kappa. By F3, any deformation with A4=lambda K4 is equivalent to (lambda/lambda0)f_ref. In this characteristic representative its coefficient is consequently

    kappa = lambda/lambda0.

Thus the ratio is forced. Four-point Ward identities alone do not see C wedge X8, which starts at five fields; **five-point uniqueness is the missing logical step**. Individual monomial coefficients in arbitrary field charts are not invariant assertions. We have not numerically evaluated lambda0 in an independently fixed gravitational and characteristic normalization. The released paper itself leaves this conversion symbolic. This is a normalization task, not a remaining deformation parameter.

For the nonzero characteristic read used in O1, choose the paper's Witt fixture p_i=e_i (i=1..4), p5=-sum e_i, h_i=f_sigma(i)^2 with sigma=(1234), and C5=e5 wedge f5 wedge e0. The eight curvature exterior factors and C5 saturate a volume. The coefficient of z1 z2 z3 z4 in tr R^4 is 8, while that in (tr R^2)^2 is 0, before the common nonzero curvature normalization. Certificate C4 regenerates these traces. The paper's one-C argument excludes a potential-independent bosonic one-F scalar at degree eight by Bianchi antisymmetry, so the selected characteristic invariant has this nonzero five-point component. If lambda0 vanished, quartet removal would leave a standalone degree-eight quintic contact, contradicted by F3. This also explains the nonzero four-point read without assuming it from anomaly cancellation.

## F3. Five or more fields

Two separate arguments are needed: stationary tensor vanishing and the ordinary contact/BV comparison. Keeping them separate avoids losing characteristic or soft-supported classes.

### R1-R4 at the lower weight: the inventory is empty

In total degree 11, a term with translation degree p and spinor degree q=11-p has coefficient weight

    -3+p+q/2 = (5+p)/2.

Each reduced physical tensor factor costs at least one. At the minimum coefficient weight N,

    q0=2N+6-2p,
    m=(11-p)-q0=5-2N+p.

Brandt's one-Majorana-spinor translation-Koszul theorem in signature (1,10), Lemma 11.1 and equation (11.4), gives zero cohomology at p>2. The coefficient is a spectator for that algebraic differential. On p=0,1,2 the maximum coefficient weight is 7/2, allowing at most three factors. [Brandt, arXiv:1303.6211](https://arxiv.org/pdf/1303.6211).

| N | Positions m at p=0,1,2 | Lowest possible p before tau | Outcome |
|---:|---|---:|---|
| 5 | -5, -4, -3 | 5 | eliminated by tau |
| 6 | -7, -6, -5 | 7 | eliminated by tau |
| 7 | -9, -8, -7 | 9 | eliminated by tau |
| 8 | -11, -10, -9 | 11 | closed endpoint is zero |
| >=9 | <=-13, <=-12, <=-11 | >=13 | no degree-11 cochains |

For a closed cochain take its lowest translation component. Its tau-closedness follows from the lowest equation. Since p>2 it has a homogeneous polynomial tau-primitive at p+1. Subtract the **full** free differential of that primitive. All other resulting terms have larger translation degree. The finite exterior-degree induction ends at p=11, where no p=12 primitive exists and tau-closedness forces zero. Reductive averaging preserves equivariance.

Hence H^11(T_N)_{-3}=0 for every N>=5 (indeed for N>=4 in this strict tensor complex). For the nonlinear filtered complex, remove the lowest tensor-factor symbol by subtracting its full D-primitive. Factor number rises; at degree 11 and weight -3 no factor count above eight is possible. Therefore

    H^11(F^5 T,D)_{-3}=0.

There are **zero surviving CE middle dimensions and zero rank minors to calculate** at this weight. C5 certifies the integer/rational inventory. At total degree 12 the corresponding factor cutoff is four, which is a separate cutoff and is not being substituted for the degree-11 deformation statement. No open-orbit comparison, N7/N8/N9 matrix, or order-two 129-minor is needed.

There is no contradiction with the existence of R^4: an ordinary characteristic invariant need not be represented in this strict tensor subcomplex with the same action-field filtration. One cannot deduce ordinary first-order uniqueness from this empty inventory alone.

### Ordinary contacts: a four-hard shift gives a direct vanishing proof

Let A_n be a polynomial supersymmetric contact of normalized degree d=8, n>=5, after **all lower BV valences** have been aligned. Choose four generic hard momenta a,b,c,d in a nondegenerate four-plane; four arbitrary vectors fit such a plane on a dense open. The remaining momenta need not lie in it, and all eleven-dimensional polarizations are retained. Test the hard legs by gravitons --++ and leave all other states arbitrary.

This tester detects the full Ward tensor. For one of eight flavors the hard charges act on Lambda(K^4). Relative to the tester, their four leading creation directions have determinant proportional to <ab>[cd]. If this is nonzero, their ordered products span all 16 states, by the exterior-degree filtration. For eight flavors they span 16^8=256^4 states. The full Ward identities move each hard charge onto the untested legs, so zero for the tester with every remaining state implies zero for all states. Hard momentum conservation is not assumed in this argument. C1 checks cyclic rank 16 at an explicit nonconserved hard tuple.

Keep lambda_a,lambda_b,tilde-lambda_c,tilde-lambda_d fixed and set

    delta tilde-lambda_i = z sum_{j=c,d} M_ij tilde-lambda_j,  i=a,b,
    delta lambda_j = -z sum_{i=a,b} M_ij lambda_i,            j=c,d.

This preserves total momentum and each null equation. A generic M keeps every hard momentum nonzero at every finite z. The contact read is rational in z; local polarization references can be chosen with unit denominators near each finite point and reference changes are pure gauge. Thus it has no finite poles and is a polynomial in z.

Put t=1/z and scale every momentum by t. The four hard momenta tend to a regular, noncollinear conserved quartet, while the other n-4 momenta are soft. Each tested hard graviton polarization contributes t^2. A normalized soft fermion is rescaled by t^(1/2). Homogeneity gives the exact relation

    A_n(z) = t^(8-d) Ahat_n(t).

Every independently soft external leg of a local gauge-invariant contact costs at least one power of its soft momentum, after removing its fermion normalization. To see this, the zeroth soft coefficient is independent of the soft null direction v. The gauge Ward identity annihilates the span, as v varies, of v_(a xi_b) for the metric, v wedge u wedge w for the three-form, and v_a chi with slash(v)chi=0 for the gravitino. Their spans contain the entire physical tensor representation: respectively traceless symmetric, three-form and gamma-traceless vector-spinor. Equivalently for the metric, the open symmetric coefficient must preserve every null line and hence is proportional to the metric, which kills physical polarizations. Consequently the constant soft coefficient vanishes for every species.

The hard null-shell sum map is a submersion when two hard momenta are nonparallel: the annihilator of its tangent image is the intersection of their one-dimensional normal lines and is zero. Independent soft scales can therefore be accompanied by regular hard recoil. In local analytic coordinates the contact vanishes on each soft coordinate hyperplane; after stripping fermion square roots it is divisible by their product. It follows that

    A_n(z) = O(t^(8-d+n-4)) = O(t^(n-4)).

For n>=5 this polynomial in z decays at infinity and is identically zero. Cyclic hard detection and density give vanishing of the complete eleven-dimensional contact. The epsilon tensor was never prohibited, so the argument includes parity-odd contacts. C3 checks a nonempty open set of shift data: finite-zero exclusion determinants (1,-4,-2,-1), original hard-span rank 4, limiting rank 3 and nonzero hard pairing -1. These certify the required open set; the soft and polynomial arguments establish the universal conclusion.

For this task it would suffice to use the shift only at n=5,6, then the all-weight stationary comparison for n>=7. The direct argument also explains why nothing new can first occur at larger valence at degree eight.

### R5: vanishing amplitudes imply ordinary BV equivalence

Use the **actual** joint gauge-Ward kernel in the tensor product of Euler cokernels modulo total momentum. Do not replace it without proof by the tensor product of one-leg curvature Ward modules. At degree eight the order-two high-weight comparison (>11) cannot be used at n=4,5,6.

The ordinary Euler converse in the classification appendix instead uses the kinetic resolutions, whose lengths are at most 2,2,4 for metric, gravitino and three-form. On nonsoft charts light-cone elimination splits free gauge blocks and physical blocks over the null quadrics. Gauge Ward identities remove the free gauge outputs. The conserved null scheme is integral for n>=4 by the last-null-quadric argument; generic physical zero therefore gives zero on the nonsoft patch.

At a proper soft stratum with s>=1 soft legs and k other null factors, the remaining resolution length is at most 4s+k, while the height is at least 11s+k-1. Their difference is 7s-1>0. At the simultaneous origin, after conservation the margin is 11(n-1)-4n=7n-11>0 for n>=3. The rank/grade acyclicity criterion and depth lemma exclude positive homology and soft-supported submodules in the generated Euler quotient. Thus a vanishing gauge-Ward contact is an actual sum of free Euler multiples and a divergence with polynomial multipliers. C5 checks the margins, with the general formulas giving all-valence coverage.

Use the physical-antifield-linear generator to remove the action body. In the residual free BV cocycle let a_j be the lowest positive-antighost term. Its Koszul-Tate differential is a divergence. Euler differentiation with respect to every freely prolonged local ghost removes that divergence; the proper strict Koszul-Tate splitting supplies primitives. Pair them back with ghosts, their positive pure-ghost weights and graded signs, and divide by j. The integrated weighted ghost Euler identity removes a_j modulo a divergence. This includes commuting supersymmetry ghosts and the reducible form tower. At fixed valence the antighost filtration is bounded, so the induction terminates.

Subtract the **full** classical BV coboundary before increasing valence. This preserves every induced tail and yields A-(lambda/lambda0)f=s0 F modulo d_H as a formal valence series. Locality survives: at ghost number -1 the intrinsic weight of a generator is at least one, and fixed weight bounds its derivative order. No inverse momentum or inverse curvature enters the resulting field changes.

### Parity-odd C wedge G4 wedge p1 and its square

This bare term has derivative weight five, hence relative weight ell^3, not ell^6. Its transported square can contribute at ell^6 and must not be mistaken for an independent homogeneous deformation. On a local frame chart put P=p1(R)=dQ3 and C'=C+bQ3, G'=G+bP, b=a ell^3. In the +C G^2/6 convention,

    [S]_b   = (1/2) C G P - P wedge *G + full fermionic/BV companions,
    [S]_(b^2) = (1/2) C P^2 - (1/2) P wedge *P + transported companions.

Integration by parts gives Q3 G^2 equivalent to C G P and Q3 G P equivalent to C P^2. C6 verifies the two CS coefficients by exact expansion. The cotangent lift transports the Lorentz variation of Q3 and the full gauge resolution. The first variation is D_F S0 and the second D_F^2 S0/2; the latter satisfies an **inhomogeneous** master equation with source -{D_F S0,D_F S0}/2. After aligning the ell^3 sector this transported square disappears. An independent closed ell^6 addition is still allowed, but the theorem says it is precisely the f line.

A bare CS monomial without its companions is not the claimed exact BV cocycle. Likewise a first-order cohomology theorem does not fix every isolated monomial coefficient in arbitrary charts. The local/global distinction agrees with Tsimpis's discussion of the order-ell^3 flux shift. [Tsimpis, hep-th/0407271](https://arxiv.org/pdf/hep-th/0407271).

## F4. Superspace and the checked literature

The conclusion for torsion is restricted: among superspace deformations obtained from these ordinary variational classes by the project's component-to-superspace construction, there is at most the same single physical deformation parameter, after compatible conventional and field redefinitions. It does not prove that every class in H_F^{0,4}(phys), or the equivalent torsion deformation complex, admits that variational realization, nor that the map has no additional presentation kernel. Consequently **do not close `open-torsion-class` on this report alone**. The missing stronger statement is a variational/component comparison on arbitrary first-order spinorial classes, with the same locality, spectrum and equivalence relation. No dimension for its cokernel has been computed here; this is outside F1-F3, which are settled on the specified classical inputs.

The cited papers were downloaded, hashed and checked beyond their abstracts:

- **Howe-Tsimpis, hep-th/0305129**, sections 5 and 7, especially before (59), (63) and the discussion on printed pp. 21-22: the anomaly-fixed argument uses an at-least-quartic restriction and lower seven-form cohomologies. Their p>=3 tau-vanishing was then conditional; Brandt supplies that algebraic input. They also discuss a possible second characteristic invariant. This paper alone is not an unrestricted BV uniqueness theorem. Action valence and the valence of a differentiated torsion constraint must not be identified. [Paper](https://arxiv.org/pdf/hep-th/0305129).
- **Cederwall-Gran-Nilsson-Tsimpis, hep-th/0409107**, introduction, section 3 and Appendix B: the general linearized deformed torsion/Bianchi system constrains allowable tensor superfields; it does not compute the entire local physical-coefficient deformation cohomology. Footnote 5 invokes the qualified anomaly-compatible uniqueness argument. [Paper](https://arxiv.org/pdf/hep-th/0409107).
- **Peeters-Vanhove-Westerberg, hep-th/0010167v4**: the component completion and supersymmetry transformations through second order in fermions provide an important R^4 check, not an all-fields exhaustion proof. We use no numerical coefficient from it without reconciling conventions. [Paper](https://arxiv.org/pdf/hep-th/0010167).
- **Wang-Yin, arXiv:1505.05861**, section 4.4: the four-point lift and five-point exclusion support the result. Their general F-term exhaustion in eleven dimensions is explicitly a conjecture; this report does not use it as a theorem. [Paper](https://arxiv.org/pdf/1505.05861).
- **Soueres-Tsimpis, arXiv:1612.02021**, section 4.1, (4.15)-(4.17), must also be acknowledged: they construct additional candidate superspace superinvariants under their Bianchi/Weil-triviality hypotheses and discuss lower-field terms. Counting such forms is not automatically counting independent ordinary BV classes modulo field changes. No explicit ordinary independent cocycle from these expressions has been produced here. Under the ordinary-category hypotheses it must fall under the comparison proved above. An explicit translation of their additional expressions into BV canonical representatives has not been carried out; their discussion is a reason to keep the unrestricted superspace claim separate. [Paper](https://arxiv.org/pdf/1612.02021).

## Dependencies, certificates and replay

This is a proof in the same sense as the released rigidity audit: exact finite certificates plus identified analytic, geometric and classical inputs, rather than a formal proof-assistant verification. The following inputs are imported, not silently claimed as freshly reconstructed:

1. **O1 existence and the classical CJS data:** the initialized local BV lift, its complete multiplet and proper gauge resolution. Sources: order-two paper section 7, Appendix A, and the first-order/source files captured in `inputs/release/`.
2. **Low-valence alignment:** maximal massless cubic uniqueness and the ordinary polynomial kinetic/Euler comparison, including at three points. Sources: order-three classification appendix, final subsection; released classification audit B4. This is needed for “every” deformation in the fixed asymptotic category. If the full lower BV sector is prescribed as in order-two rigidity, it is already part of that fixed-sector hypothesis.
3. **Tree Ward identity and local BV induction:** decoupling on the complete free gauge resolution, proper strict Koszul-Tate resolution and freely prolonged ghosts. Sources: order-two main text (Ward identity with amputation and Higher-factor rigidity), classical appendix, and classification appendix. The Euler soft-stratum argument is restated above to show that no weight->11 comparison is being used.
4. **Translation-Koszul theorem:** Brandt Lemma 11.1, specifically one Majorana spinor in (1,10), with arbitrary spectator coefficients. Needed for the separate stationary statement; the ordinary eight-derivative contact exclusion also has the direct shift proof.

We do **not** need the order-two six-through-nine-factor rank matrices, fourteen-derivative six-point vanishing, or the conjectured exhaustion of eleven-dimensional F-terms for this ell^6 proof.

Fresh checks in `scripts/verify_first_order.py` (standard library only) produce `certificates/first-order-exact.json`:

| Check | Exact result | What it certifies |
|---|---|---|
| C1 | Ward rank 15/16; hard cyclic rank 16/16 | one-flavor kernel and nonempty cyclic-test open set |
| C2 | 16s^2,16t^2,16u^2; 32s^4,32t^4,32u^4 | universal polynomial trace identities and coprime reads |
| C3 | (1,-4,-2,-1); ranks 4 and 3; pairing -1 | admissible conserving four-line shift |
| C4 | trace coefficients (8,0); G2 trace ratio 1/4 | nonzero characteristic read and Cartan identity |
| C5 | empty p<=2 inventory at N>=5; positive depth margins | exact weight and codimension arithmetic |
| C6 | CS coefficients 1/2 and 1/2 | transported parity-odd linear and square terms |
| C7 | 19 SHA-256 checks, plus current public-file comparison | input integrity and unchanged read sources |

The small ranks are rational Gaussian elimination, all polynomial traces are over Q, and no floating-point arithmetic is used. The cyclic-test fixture is not substituted for the exterior-filtration proof; the characteristic trace is not substituted for O1 existence; the depth inequalities are not substituted for the imported kinetic resolutions. This states the precise limits of the certificates.

From this directory run:

    python -B scripts/verify_first_order.py

On this host the executable is:

    (a Python 3 interpreter; path omitted in the release)

The script also checks live release files against their saved hashes. A future release edit will intentionally cause an integrity failure; the original hashed snapshots remain under `inputs/release/`. `scripts/capture_inputs.py` is acquisition/provenance code, not required for the mathematical replay. PDFs were text-extracted with pypdf and checked against TeX; the first-order proof pages 16-17 were rendered and visually inspected. PDF extraction emitted optional-font warnings, so ambiguous formulas were read from source or page images rather than inferred from damaged text.

No remaining finite matrix problem exists for F1-F3 after the named inputs are accepted: the independent parameter count is **one**, the fixed-quartet kernel dimension is **zero**, and all surviving p<=2 five-or-more-factor stationary middle rows at this weight have dimension **zero**. Absolute numerical source-to-amplitude normalization and unrestricted spinorial-class rigidity are separate, explicitly unproved tasks.


## F5. Hyakutake-Ogushi candidates: exact five-point separation and the IIA control

**Verdict.** The difference is nonzero at five points. With the conventions and common momentum fixture below, its five-graviton component is **96**, and its one-three-form/four-graviton component is **96**. These are two different external-state components, not numbers to be added. The curvature component is checked both from the Lovelock Euler tensor and from an independent vielbein/connection expansion. Consequently the two candidate bosonic actions cannot both admit full eleven-dimensional supersymmetric completions with the stated local CJS spectrum while retaining these physical amplitudes. This is consistent with the deliberately partial Noether check in the cited papers. The corresponding ten-dimensional argument fails specifically for a soft physical dilaton.

### F5.1. Conventions and what is being compared

Normalize the common t8 t8 R^4 coefficient to one and define

    I_E = integral [ e t8 t8 R^4 + (1/24) e epsilon11 epsilon11 R^4 ],
    I_C = integral [ e t8 t8 R^4 - (1/12) epsilon11 t8 C R^4 ],
    Delta = I_E-I_C.

Here C is the potential denoted A by Hyakutake-Ogushi. Their formulas appear in hep-th/0508204, (2), (18), (20); the numerical prefactors multiplying the separate solutions have been divided out before subtraction. [Hyakutake-Ogushi, short paper](https://arxiv.org/pdf/hep-th/0508204).

Use a metric perturbation g=eta+sum z_i h_i exp(i p_i.x), h_i=v_i tensor v_i, and the linearized curvature

    R_i,ab cd = (1/2) (p_i wedge v_i)_ab (p_i wedge v_i)_cd.

A contact read is the coefficient of z1 z2 z3 z4 z5 in the integrated density, with the momentum delta function and the common S-matrix factor i suppressed. There is no additional 1/5!. Set the upper epsilon density to +1 on the ordered basis below, with the lowered epsilon -1, so epsilon^11 epsilon_11=-11!. The generalized Kronecker delta is the determinant delta, with no normalized antisymmetrization factor. Thus

    epsilon11 epsilon11 R^4 = -3! delta8 R^4 = -96 L4,
    L4 = (1/16) delta8 R^4.

These conventions reproduce the epsilon contraction in hep-th/0601092, Appendix B, (B.3); that equation's bracketed delta has an additional 1/8!. [Hyakutake-Ogushi, extended paper](https://arxiv.org/pdf/hep-th/0601092).

The leading quartic piece of L4 is a total derivative, not merely zero on a particular four-point helicity test. Therefore its five-point read must include the nonlinear curvature, inverse metric and density contributions. Keeping only four linear curvatures and a guessed determinant factor would not compute the requested contact. The methods below retain all of them modulo a divergence.

### F5.2. One explicit common momentum fixture

Work in the complexification of Lorentzian eleven-dimensional space. Choose covectors

    (e1,f1,e2,f2,e3,f3,e4,f4,e5,f5,e0),
    e_i.f_j=delta_ij,  e0.e0=1,

with every other pairing zero, and take this ordered basis to have upper epsilon +1. Its metric determinant is -1. All calculations in this basis use rational numbers; no assertion about its real signature is needed.

Choose

    p1=e1, p2=e2, p3=e3, p4=e4,
    p5=-(e1+e2+e3+e4).

Every momentum is nonzero and null, and their sum vanishes. For the first four gravitons use

    v1=f2, v2=f3, v3=f4, v4=f1,       h_i=v_i tensor v_i.

For the five-graviton component put

    v5=e1+f1-f2+e5-f5,                h5=v5 tensor v5.

The checks are exact: p_i.v_i=0 and v_i^2=0 for all five legs. In particular p5.v5=-(1-1)=0 and v5^2=2-2=0. Each graviton is transverse and traceless.

For the one-C/four-graviton component replace only the fifth polarization by

    C5=-e5 wedge f5 wedge e0.

It obeys contraction(p5,C5)=0. This is a valid complex physical three-form polarization. The momenta have all pairings zero, but the contact is polynomial, so the evaluation has no singular denominator. A second, nonzero-Mandelstam fixture is also supplied in the replay.

### F5.3. Full epsilon-epsilon five-graviton contact

Vary the Lovelock density with respect to the covariant metric. Its first nonzero Euler derivative is quartic in linear curvature:

    E^{ab}_{[4]} = (1/32) eta^{bc}
        delta^{a a1 b1 ... a4 b4}_{c c1 d1 ... c4 d4}
        R1_{a1 b1}^{c1 d1} ... R1_{a4 b4}^{c4 d4}.

Here R1 denotes the complete linear curvature of the sum of waves, not a particular external label. The derivative-of-variation terms cancel by the curvature Bianchi identity after integration by parts. Euler homogeneity then gives the complete quintic density modulo a divergence as

    [e L4]_[5] equivalent to (1/5) h_ab E^{ab}_{[4]}
                         = (1/160) h delta9 R1^4.

For an omitted label i define the nine-vector list

    V_i = (v_i, p_j1,v_j1, p_j2,v_j2, p_j3,v_j3, p_j4,v_j4),

where j1,...,j4 are the other labels, and D_i=det Gram(V_i). Antisymmetrizing the two slots of every linear curvature gives

    h_i delta9 product_{j != i} R_j = 2^4 D_i.

The four ordered curvature slots give 4! assignments. Therefore

    A5(e L4) = (4! 2^4/160) sum_i D_i = (12/5) sum_i D_i,
    A5((1/24)e epsilon11 epsilon11 R^4) = -(48/5) sum_i D_i.

In the displayed fixture the script obtains

    (D1,D2,D3,D4,D5)=(-2,-2,-2,-2,-2),
    A5(e L4)=-24,
    A5(e epsilon11 epsilon11 R^4)=2304,
    A5(Delta; h1,h2,h3,h4,h5)=96.

For intuition, after removing components in span(e1,...,e4,f1,...,f4), the extra direction in v5 is e5-f5, of norm -2. The eight-dimensional paired block has determinant +1. Momentum conservation makes the five choices of omitted momentum give the same determinant. The replay calculates all five separately and also checks each determinant by pairing explicit nine-fold exterior products.

**Independent expansion check.** Write

    D=epsilon_{a1...a11} R^{a1a2} wedge ... wedge R^{a7a8}
                                  wedge E^{a9} wedge E^{a10} wedge E^{a11},
    e epsilon11 epsilon11 R^4 = 16 D.

Use E_[1]^a=(1/2)v_i^a v_i and omega_[1]^{ab}=-(i/2)(p_i^a v_i^b-v_i^a p_i^b)v_i on wave i. At quintic order the d omega_[2] term is a divergence against three closed d omega_[1]'s and constant frames. The remaining terms are four linear curvatures with one E_[1], and three linear curvatures with one omega_[1] wedge omega_[1]. Exact expansion yields

    D5 from E_[1]                         = 720,
    D5 from omega_[1] wedge omega_[1]      = -576,
    D5 total                              = 144.

Multiplication by 16/24 gives 96 again. The commutator expansion used for the connection term is implemented explicitly in the replay; it is not a re-use of the Lovelock Euler coefficient.

As a separate check away from the all-pairings-zero locus, `regular_fixture` in the certificate uses rational conserved momenta with a four-dimensional nondegenerate hard span and a nondegenerate screen metric. Its five Gram determinants are all -729/64 and its Delta five-graviton component is 2187/4, again nonzero. The full metric, momenta and polarizations are in the certificate.

### F5.4. Exact C wedge X8 contact, including normalization factors

Let B_i=p_i wedge v_i and M_i=(1/2)(p_i^sharp tensor v_i-v_i^sharp tensor p_i), so the matrix-valued curvature two-form is R_i=M_i B_i. Define

    X8(R)=tr R^4-(1/4)(tr R^2)^2,
    C=(1/3!) C_abc dx^a wedge dx^b wedge dx^c,
    R^a_b=(1/2) R^a_b,mn dx^m wedge dx^n.

On the same four gravitons, the coefficient before the four curvature factors of 1/2 is 8 in tr R^4 and 0 in (tr R^2)^2. The cyclic ordering of the B_i contributes a minus sign in the ordered basis; the chosen minus sign in C5 cancels it. Direct matrix traces and exterior products in the replay give

    [C5 wedge X8]_{z1 z2 z3 z4} = 1/2.

For commuting curvature two-forms, the t8 trace identity gives

    t8(R,R,R,R)=24 X8(R).

Converting forms to the component epsilon contraction is essential:

    epsilon11 t8 C R^4 d11x
       = 3! (2!)^4 C wedge t8(R,R,R,R)
       = 2304 C wedge X8.

Consequently

    Delta_C = (1/12) epsilon11 t8 C R^4 = 192 C wedge X8,
    A5(Delta; h1,h2,h3,h4,C5)=192*(1/2)=96.

The replay independently obtains 1152 for the raw epsilon11 t8 C R^4 contact before division by 12. Reversing Delta or reversing the relevant orientation convention changes the corresponding sign, not nonvanishing. The pure-gravity term has no contribution to this external-state component, and the C term has no five-graviton contribution.

### F5.5. What F3 implies, and what the Noether papers actually checked

Suppose both candidate bosonic actions admitted full local BV completions. Their identical four-graviton read would, by F2, imply identical **complete multiplet** quartets. Align the lower BV terms and subtract. The first remaining amplitude would be a polynomial supersymmetric five-point contact of degree eight. F3 makes it zero, contradicting the nonzero five-graviton read above. The latter is sufficient even without making any assumption about missing flux-dependent interactions: those cannot alter a pure five-graviton tree through an internal form or fermion at this valence. The common pure-gravity quartic cancels, while the Lovelock quartic is a divergence. Thus this channel has no lower difference vertex to sew.

The precise conclusion is that the two candidates cannot both be promoted, with these bosonic amplitudes unchanged, to independent supersymmetric deformations in the project's category. Their difference is **not** a local field redefinition. At most one parameter direction in the proposed two-parameter bosonic family can survive the full equations. These computations alone do not select that direction, nor do they prove that either named basis candidate separately is the correct full invariant. They also do not identify a particular uncancelled gamma-matrix tensor or the first power of the gravitino at which a chosen attempted completion fails. What they locate is an unavoidable failure of the **full five-particle Ward system**, outside the subset checked in those papers.

The extended paper, section 4.1, checks selected variations linear in the gravitino and independent of the three-form, with at most one explicit covariant derivative in the selected variation classes. Its ansatz is R^4, C R^4, R^3 psi psi_(2), and R^2 psi_(2) D psi_(2). Section 5 after (5.4) leaves 13 fermionic parameters for flux-dependent checks; section 6 lists the four-form-strength sector as future work. [Extended paper, sections 4.1, 5, 6](https://arxiv.org/pdf/hep-th/0601092).

The short paper also explicitly postpones three-form-dependent variations after (20) and in section 5. [Short paper, sections 4-5](https://arxiv.org/pdf/hep-th/0508204). Thus the unresolved equations need not first appear at four fermions or at a later power of ell: already omitted flux/one-fermion variations can impose additional restrictions at order ell^6. F3 proves that the unrestricted Ward equations cannot all be satisfied for the difference; an explicit Noether residual has not been calculated here.

This conclusion concerns the candidate extension problem, not an error in a claimed complete BV certificate: the papers report and delimit a partial calculation, and the present result does not invalidate their solved restricted linear system.

### F5.6. Control: why two ten-dimensional IIA invariants survive

The string-frame tree and one-loop R^4 terms have respective dilaton factors exp(-2 phi) and 1; see hep-th/0508204, (1). [Short paper, equation (1)](https://arxiv.org/pdf/hep-th/0508204). Passing to Einstein frame, g_string=exp(phi/2)g_E, multiplies a constant-dilaton R^4 density by exp(phi/2): the volume gives exp(5 phi/2) and the four curvatures give exp(-2 phi). Hence the four-point coefficient functions are proportional to

    f_tree(phi)=exp(-3 phi/2),
    f_loop(phi)=exp(phi/2).

Normalize the two coefficients to agree at a background phi0. With delta phi=phi-phi0 their difference has

    f_tree_normalized-f_loop_normalized
       = exp(-3 delta phi/2)-exp(delta phi/2)
       = -2 delta phi + O(delta phi^2).

In units where their common four-point tensor is K4, the zero-momentum dilaton insertion in the difference is therefore **-2 K4**, which is nonzero. The value -2 uses the scalar coordinate phi; canonical rescaling of phi rescales this number by a nonzero constant. Derivative-dilaton terms vanish in this single-soft limit. Since the normalized complete quartic difference vanishes, its five-point contact has no factorization pole whose residue could account for this constant.

This pinpoints the failed step of F3. A physical scalar has no longitudinal gauge tester. There is no Ward identity forcing its contact to acquire a factor of its soft momentum. With four hard gravitons and one soft dilaton,

    A5(z)=t^(8-d) Ahat5(t)=Ahat5(t),       d=8,
    Ahat5(t)=constant+O(t),

rather than O(t). The polynomial in z is only bounded at infinity; a nonzero constant is permitted. The hard-supercharge cyclicity argument can still hold: it does not eliminate the missing scalar soft zero. The two IIA invariants are consequently compatible with the corrected version of the shift reasoning.

There is no analogous scalar in the uncompactified 11D CJS multiplet: its little-group representations are the graviton 44, three-form 84 and gravitino 128. The scalar visible after restricting momenta to a four-plane, or after circle reduction to IIA, is a polarization component of the eleven-dimensional graviton. For full 11D kinematics one can vary a soft null direction through all eleven dimensions. The leading open graviton coefficient must then preserve every null line, hence be proportional to eta; its contraction with a physical traceless graviton is zero. Restricting the soft direction to ten dimensions removes this implication for the circle polarization and produces the genuine IIA dilaton. Thus the apparent lower-dimensional scalar is not an 11D loophole.

### F5.7. Replay and provenance

Run from this research directory:

    python -B scripts/verify_F5.py

It uses only the Python standard library, integers and fractions.Fraction. The result is `certificates/F5-five-point-exact.json`. It verifies nullness, conservation, transverse/traceless graviton states, transverse C, five generalized-delta determinants, their exterior-product cross-check, the independent frame/connection expansion, the characteristic matrix traces and wedge signs, the component/form factorial conversion, the second momentum fixture and the IIA dilaton exponents. The two newly read PDFs are recorded in `inputs/F5-manifest.json` with SHA-256 hashes, which the replay checks. The Noether-scope and epsilon-convention pages were rendered and visually checked against the extracted text.

The exact results are: Delta(5h)=96, Delta(C+4h)=96 on the displayed common momenta; Delta(5h)=2187/4 on the second fixture; normalized IIA soft-dilaton difference=-2 K4. There is no probabilistic arithmetic and no helper-agent computation. All new files and this append are confined to the authorized first-order folder; public I8 remains read-only.