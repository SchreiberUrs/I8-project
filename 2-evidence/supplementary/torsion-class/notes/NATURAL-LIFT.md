> Final result: T3 is proved by the filtered-rank and component-detection argument in TORSION-CLASS.md. The stronger full-nonlinear vanishing computation described below was not needed.

# Natural lifting: a finite remaining problem

## The distinction that must not be dropped

An isomorphism of normalized stationary body algebras is not, by itself, a natural substitution of supercoframes, connection and fluxes. The local generator constructed by the marked R5 argument may use potential or frame-chart representatives. Odd normal completion is unique *after a law is fixed*. Applying the completion functors on the two sides gives an isomorphism in normal coordinates; it does not prove that this isomorphism is a homogeneous covariant polynomial in the intrinsic superjets. Neither the 11,594-column joint slot rank nor O2-superspace asserts this additional claim.

The remaining T3 question is the kernel of the map from admissible natural superspace laws (modulo natural substitutions) to the ordinary local resolved-equation deformation cohomology. T1 and T2 imply that two unit-source laws have the same component class. They do not yet annihilate this kernel.

## A smaller sufficient computation in the seven-form complex

Subtract the standard law with the same source. Denote the homogeneous first variations of G4,G7 by g,h. The lowest three seven-form Bianchi equations use only the classical differential: a variation of the differential acting on the classical G7, whose first slot is (5,2), cannot contribute at vector degrees 0,1,2. The quadratic term first contributes Theta2*g_(0,4) at (2,6), where Theta2 is the classical membrane (2,2) slot of G4.

The release has already proved that h_(0,7) can be removed naturally, without a quartic assumption. Its complete physical coefficient space consists of one W*rho and three F^2*rho covariants. The respective nonzero derivative tests are 4096 and the 3 by 3 determinant 550906865123328. Our independent character calculation recovers these four covariants. We recheck the displayed determinant; we do not claim to have rerun the complete published contraction engine.

After this normalization:

    tau h_(1,6) = 0,
    d_s h_(1,6) + tau h_(2,5) = 0,
    d_0 h_(1,6) + d_s h_(2,5) + tau h_(3,4) = Theta2*g_(0,4).

Thus z=[h_(1,6)] belongs to H_F^(1,6)(phys) at coefficient weight 4. If this group vanishes, write z=d_F ell with ell in H_tau^(1,5) at weight 7/2. Subtract the full natural exact six-form redefinition of G7, not just its (1,6) component, to set h_(1,6)=0 while retaining h_(0,7)=0. Then h_(2,5) is tau-closed.

Brandt's p=2 generator identifies H_tau^(2,q) with Theta2 times R_(q-2), where R=K[s]/(s Gamma^a s). There is no extra annihilator: a polynomial annihilating the membrane class vanishes on the dense pure-spinor orbit, where its two-form bilinear is nonzero, and the quadratic ideal is reduced. Hence h_(2,5)=Theta2*b_(0,3) modulo a tau boundary. The next equation implies

    [g_(0,4)] = d_F[b_(0,3)].

A natural three-form substitution removes this: G4 -> G4-beta dB3, G7 -> G7-beta G4*B3, with the corresponding conventional frame changes. The source changes from the connection only at beta^2. The algebraic four-form reconstruction with zero lowest class gives the classical torsion constraints and equations; its finite constant sections preserve naturality. Once geometry and G4 agree, the difference of the G7 forms is a natural closed seven-form and can itself be subtracted under the equivalence relation of the brief. In particular one does not need a separate proof that H_F^(2,5) vanishes for this sufficient route.

This gives a concrete sufficient certificate for T3:

    H_F^(1,6)(phys)_(weight 4) = 0.

It is not being asserted here that this stronger vanishing is necessary. A nonzero class can fail to extend, have zero connecting class, or be removed by a more general allowed flux substitution.

## Exact dimensions and the missing ranks

Let V_(a1,a2,a3,a4,a5) denote the B5 irrep with those Dynkin labels. The independent free on-shell jet generators are

    D^j F:   V_(j,0,0,1,0),  weight2=2+2j, even;
    D^j rho: V_(j,1,0,0,1),  weight2=3+2j, odd;
    D^j W:   V_(j,2,0,0,0),  weight2=4+2j, even.

Covariant derivative commutators and the nonlinear Ricci/divergence equations express omitted jets in higher field degree. Thus these generate the associated graded of the classical normal tensor jet algebra. At any fixed weight the filtration is finite. Its filtered vector-space dimension equals the sum of these graded dimensions; no inference about differential ranks follows from that fact.

Write P_n for its doubled-weight-n piece. The pure-spinor and Koszul modules are

    R_q = sum_(j=0..floor(q/2)) V_(0,j,0,0,q-2j),
    H_tau^(1,q) = sum_(j=0..floor((q-2)/2)) V_(1,j,0,0,q-2-2j),
    H_tau^(2,q) = R_(q-2).

The script verifies the H_tau^(1,q) character for q=2..7 from the complete Koszul Euler character, the established absence of p>2 homology and the membrane module. It also checks the R_q dimensions against the independent Hilbert numerator (1,9,34,66,66,34,9,1)/(1-t)^23. Freudenthal recursion, Weyl alternation and representation-valued Newton identities use integers/Fractions only; a separate binomial-product Hilbert calculation checks the dimensions at every weight and factor number.

The finite space C^(p,q) used below is (H_tau^(p,q) tensor P_(2p+q))^Spin for the homogeneous seven-form difference. Its incoming, central and outgoing dimensions at p=1 are:

| Factors | C^(1,5) | C^(1,6) | C^(1,7) |
|---|---:|---:|---:|
| 2 | 14 | 17 | 18 |
| 3 | 31 | 101 | 195 |
| 4 | 0 | 26 | 202 |
| Total | 45 | 144 | 415 |

Construct the *full classical* spinorial differential, including its nonlinear terms, as

    A: K^45 -> K^144,
    B: K^144 -> K^415.

The outstanding sufficient certificate is

    B*A=0,   rank(A)+rank(B)=144.

There are at most 66,240 scalar entries in the two dense matrices (6,480+59,760), before exploiting the factor filtration. A rational or integer basis and nonzero rank minors, together with the universal B*A identity and spanning certificates for the covariants, would settle this route. These derivative matrices have NOT been constructed in this work. Character counts, a derivative-free subcomplex and a finite collection of unchecked evaluations must not be substituted for these ranks.

If cohomology remains, there is a precise next test. For a cycle z choose a tau-closed representative h_(1,6) and solve tau h_(2,5)=-d_s h_(1,6). Its connecting class is

    delta[z] = Theta2^(-1)[d_0 h_(1,6)+d_s h_(2,5)]
              in H_F^(0,4)(phys)_(weight 5).

Changing the choice of h_(2,5) changes g by a d_F boundary, so this is well defined on the indicated cohomology. Its nonzero image must still be tested for completion of all higher Bianchi equations, D2 flatness, and the additional natural flux equivalences of Definition 2.4. No nonzero character multiplicity, or even nonzero truncated cohomology, is an inequivalent deformation by itself.

## Four-form fallback

The fully general four-form cochain count is

    C3=422 -> C4=2247 -> C5=9256,
    Cq=(R_q tensor P_(q+6))^Spin.

Its factor splits are (13,223,186), (22,652,1381,192), (23,1261,5495,2477) for factors 2,3,4,(5). The matrices have sizes 2247 by 422 and 9256 by 2247, at most 21,746,466 dense entries. A rank sum of 2246, together with the known nonzero standard class, would prove the stronger assertion dim H_F^(0,4)=1 and settle natural rigidity. This is another sufficient route, not a computed rank. The only conclusion currently certified numerically is the size of these spaces.
