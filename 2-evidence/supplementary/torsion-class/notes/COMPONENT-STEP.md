# Component reduction and the marked-leg lemma

Working note, 2026-11-17. This is a proof in the ordinary local component category; it does not establish a natural superspace inverse. Inputs are the released classical proper resolution, its polynomial kinetic/Euler detection theorem (R5), and the F2/F3 Ward and shift arguments. All uses of an auxiliary copy below are algebraic bookkeeping, not extra physical fields.

## T1: objects and equivalences

Use D2=K[beta]/beta^2. Consistency means a flat deformation of the classical universal constrained jet algebra, with the classical multiplet and no new independent equations. The literal fact that the exterior Bianchi expressions have square zero is insufficient: the release exhibits nonflat laws with beta X_(0,8)=0 already at first order.

The order-three superspace section supplies the required construction without an action. Let A be the free body jet algebra, U the normalized superspace algebra, and I=ker(A -> U). The classical comparison and two-step nilpotent lifting make A -> U surjective. Flatness gives I intersect beta A=beta I. Lift the CJS Euler generators to E=E0+beta E1. Subtracting the classical ideal representative twice shows that the prolongations of E generate I. For any classical identity Z0 E0=0, saturation expresses Z0 E=beta B E; consequently (Z0-beta B)E=0. The strict classical resolution then lifts, degree by degree, by positive-degree Koszul--Tate acyclicity. Residual body gauge parameters on the odd radial slice remain free, including local supersymmetry and the entire reducible three-form tower. The result is Q0+beta B, [Q0,B]=0, with B an evolutionary local coderivation of degree one.

All these constructions use finite jets at a fixed weight. A slot A_(p,q) has first coefficient weight w(A)+p+q/2+6. Spinor derivatives of intrinsic tensors reduce by classical rheonomy; vector commutators give higher-factor curvature terms. Odd reconstruction divides only by positive integers (theta degree at most 32). Nilpotent substitution is finite. The covariant free normalization in the released non-variational argument removes the positive linear equation operator by polynomial row changes; the physical charges remain those of CJS.

A natural substitution restricts to local changes of e, psi and their equation/identity resolution. For the body potential there is a small additional point: the difference of the two body four-fluxes is a local four-form closed modulo I0. In the ordinary local category its characteristic cohomology vanishes at degree four. One can see the applicable bound directly in the classical normal jet resolution: the three-form has Cauchy order at most four, and the graviton/gravitino blocks require no larger order. Thus H_char^p=0 for 0<p<11-4=7. The same bound holds in the formal nonlinear classical theory by its unchanged triangular principal jet split. Constants in the coordinate-independent version have the wrong positive weight here. Hence j Delta G4=d_H a3 modulo I0 with a finite local a3; take C -> C+beta a3 and lift to the proper resolution. Its inverse is the corresponding identity-minus-beta substitution. This step permits ordinary frame-chart representatives and does not assert that a3 is a natural superspace three-form. This distinction is exactly why T1 does not prove T3. For the characteristic-cohomology theorem see Barnich--Brandt--Henneaux, hep-th/0002245, Theorem 6.4 and the coordinate-independent qualification immediately following it.

## T2: local coderivations are detected by rooted contacts

Fix the classical BV presentation of the proper component resolution. Its constant odd pairing omega0 has ghost degree -1. The deformed coderivation need not preserve this pairing. Write Qf for the linear part of Q0.

For any local evolutionary vector field B introduce a tangent copy u of all BV coordinates z, with the same parity, ghost number and engineering weights. Define

    M(B) = integral (i_B omega0)(u).

Integration by parts moves all derivatives off u. Nondegeneracy of omega0 then makes M a bijection from local evolutionary vector fields to local functionals linear in u, modulo divergences. Ghost degree is lowered by one: degree-one B gives a ghost-number-zero functional; degree-zero H gives a ghost-number-minus-one functional. Since Lie_(Qf) omega0=0,

    (Qf(z)+Qf(u)) M(B) = M([Qf,B])

with the canonical graded contraction signs. The tangent lift is an independent free copy precisely because Qf is linear. No doubled interacting theory is being assumed.

At the first remaining valence, a coderivation cocycle satisfies [Qf,B_min]=0. Its physical output, lowered by the free state pairing, is exactly the contact of the antifield-zero body of M(B_min), with one leg marked. The polynomial Euler detection proof works in this sector without change. It uses the tensor product of labelled one-leg kinetic cokernels before taking permutation invariants. Marking a leg neither changes those modules nor the soft-stratum depths. The maximal local resolution lengths remain 2 for metric, 2 for gravitino and 4 for the three-form. At a proper soft stratum the length bound 4s+k is strictly smaller than the height bound 11s+k-1; at the completely soft origin 4n<11(n-1), n>=3. The complex three-point shell has the same separate integral/regular-sequence argument as in the release. Thus no soft-supported physical Ward class is lost.

If the marked physical contact vanishes, R5 first makes the marked functional's action body an Euler multiple plus a divergence. Subtract a free BV coboundary. For a remaining cocycle with zero action body, take its smallest positive antighost term; Euler differentiation in the freely prolonged ghosts removes the divergence, strict KT acyclicity supplies a primitive, and the weighted ghost Euler identity reconstructs a local primitive of that term. This is the same proof as R5 with two free species. Project every primitive onto degree one in u. The free differential, total derivatives, weights and field-degree filtration commute with that projection. It follows that

    M(B_min)=s_f M(H_min) modulo d_H,
    B_min=[Qf,H_min]

with H_min local and polynomial in momenta. Apply the change to the whole coderivation, B -> B-[Q0,H_min], before proceeding to the next valence. Formal valence completeness and the fixed-weight finite-jet bound make this induction legitimate. This proves the non-variational analogue of R5; it does not make the original B Hamiltonian.

## The remaining amplitude steps

Positive one- and two-point corrections are removed by the vacuum/kinetic normalization. At generic complex three-point momenta take two independent orthogonal null vectors. The intersection of their slash kernels has dimension eight, so the diagonal supercharge image has dimension 24 in the 48-dimensional nondegenerate Clifford space: its common annihilator is a line. The generic ordered momentum triple is a Lorentz orbit; a scalar multiplier has no positive momentum degree. The CJS three-point tensor has degree two, hence there is no degree-eight cubic. This is a rooted argument too. The integer oscillator-matrix ranks 24 (two creation operators) and 32 (creation plus annihilation) are checked in verify_structure.py.

After removing lower corrections, the rooted four-point Ward space is a line. The same physical graviton reads as in F2 exclude denominators, so at eight derivatives its multiplier is constant. The outgoing-soft-graviton identity from the non-variational release, now at four hard legs, also identifies the four root choices: sum_i p_i A_i=0 and rank{p_i}=3 imply equality. No nonlinear invariant pairing is needed.

Subtract that multiple of the standard deformation. At every later first nonzero valence, the contact is local, gauge invariant in every leg (including the output), and annihilated by the 32 diagonal charges. F3's four-hard-leg tester and its shift require no full permutation symmetry. The other n-4 legs become soft after rescaling, and each 11D physical state has positive soft suppression beyond its spinor normalization. Thus a degree-eight polynomial contact tends to zero at infinity for n>=5 and vanishes. The marked R5 lemma removes it locally, including all equation, gauge and identity components.

Consequently, in the stated proper ordinary local component category,

    H^1(Coder_loc,[Q0,-])_(relative weight 6) = K [B_standard].

This is a new proof here, not an assertion that O3-classification already classified non-variational coderivations. It imports the same classical resolution and R5 hypotheses as the release. It still does not identify the ordinary local generator H with a natural superspace substitution.

## Source normalization

If the Bianchi source is beta kappa X8, the protected magnetic/axion component calculation of the release fixes the resulting ordinary component class to kappa times the standard unit-source class. If the source is fixed to beta X8 as in the definition, the space of laws is an affine fibre with kappa=1; lambda is not an additional freely variable parameter in that fibre. A difference of two laws in that fibre has zero ordinary component class. T3 is therefore the entire remaining question for fixed-source rigidity.
