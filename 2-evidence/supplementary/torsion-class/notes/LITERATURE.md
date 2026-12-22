> Completed reconciliation appears in TORSION-CLASS.md, including the distinction between a Weil primitive and an admissible natural Bianchi completion.

# Literature reconciliation and exact controls

## Scope of the spinorial literature

Howe--Tsimpis, hep-th/0305129, Sections 4--5, identifies the lowest four-flux deformation with H_F^(0,4)(phys), and explains the conventional removal when this class is trivial. Their uniqueness discussion before (59) assumes at least quartic field number and considers H_F^(0,7), H_F^(1,6), H_F^(2,5). The present T2 proof removes the action assumption in ordinary components. It does not, by itself, remove the natural spinorial-cohomology hypothesis. The released unrestricted h_(0,7) calculation does remove the quartic assumption at that particular lowest slot. The remaining seven-form test is specified in NATURAL-LIFT.md.

Cederwall--Nilsson--Tsimpis, hep-th/0110069, equation (2.4), supplies the representation complex used for R_q. Its unrestricted-superfield cohomology tables are not the cohomology with composite physical coefficients computed here; the paper itself discusses maximal-propagation assumptions and ambiguities in the tables. Cederwall--Gran--Nilsson--Tsimpis, hep-th/0409107, Section 3, keeps both 429 and 4290 torsion hooks and derives their constraints. It likewise distinguishes unrestricted from physical coefficients and does not count the physical weight-six classes. Cederwall's arXiv:1001.0112 supplies a complete classical pure-spinor BV action; the nonminimal operators in (2.1), (3.6) contain inverse powers of eta. Polynomiality in its superfield does not establish the needed local natural comparison or the cohomology of all non-Hamiltonian coderivations. No such comparison is inferred here.

Tsimpis, hep-th/0407271, (4.11)--(4.15), illustrates the distinction in equivalence relations with a Pontryagin shift at relative weight three. A local potential change can use a connection Chern--Simons form, whereas the present superspace category disallows noncovariant primitives. This is not an inequivalent weight-six I8 law and must not be multiplied by an invented scale to make one.

## Soueres--Tsimpis (4.15): ordinary BV triviality

Use the sign conventions of arXiv:1612.02021 for this paragraph: F=G4^(0), H=G7^(0), dH=-F^2/2. Put g=G4^(1). Their (4.15) is the body integral of

    L' = g (H + (1/2) F C).

Choose an ordinary local body primitive jg=d_H a, justified by the degree-four characteristic-cohomology argument in COMPONENT-STEP.md. There is then the exact integration-by-parts identity

    d_H a (H + (1/2) F C)
      = d_H(a H + (1/2) a F C) + a (d_H H + (1/2) F^2).

The second term is the classical three-form equation, with the full supercovariant fermion terms when present. Thus the body functional is an Euler multiple plus a divergence. Its proper first-order BV lift is trivial by the ghost/KT part of R5. Equivalently, in the convention jG4=dC with the body potential itself held as the component field, the positive curved body component jg is zero and this displayed body integral vanishes. This does not produce a second ordinary BV deformation. It also does not prove natural superspace exactness of every g: that would conflate this calculation with T3.

## Soueres--Tsimpis (4.16)--(4.17): a lowest-slot obstruction

The two proposed separate characteristic sources are U=tr R^4 and V=(tr R^2)^2. Their status in the cited paper is conditional on separate Weil triviality. In the natural physical coefficient category of this task neither separate source can occur in a flat D2 constitutive law.

Here is a concrete obstruction, stronger than an amplitude comparison. Write the most general characteristic source a U+b V. Its (0,8) component is quartic in the physical flux, because classical R_(0,2) is linear in F. The h_(0,7) coefficient has weight 7/2 and only the quadratic W*rho and the three cubic F^2*rho covariants. At field degree two, the homogeneous part of its equation forces the quadratic coefficient to vanish, using the published nonzero 4096 test. At degree three it forces the three cubic coefficients to vanish, using the published determinant 550906865123328. Nonlinear terms raise factor number and cannot change this induction. Consequently h_(0,7) can be set to zero even for the general quartic characteristic source. The remaining lowest equation requires

    tau h_(1,6) = (a U+b V)_(0,8).

A tau boundary vanishes on the pure-spinor cone. The independent integer script verify_source_obstruction.py evaluates the following explicit fixture:

* Metric diag(+,-,+,-,+,-,+,-,+,-,+).
* Exterior-algebra spinor basis indexed by five-bit masks; s_0=s_7=1, all other entries zero.
* Independent flux component F_(0,1,6,8)=1, all other independent components zero.
* Gamma matrices act by signed bit creation/annihilation as stated in the script; C=Gamma_1 Gamma_3 Gamma_5 Gamma_7 Gamma_9.

All eleven s C Gamma^a s vanish. In the release's stripped curvature units, the exact traces are

    tr barR^2 = 48,
    tr barR^4 = 576,
    (tr barR^2)^2 = 2304.

Thus the necessary relation is a+4b=0. The standard source U-(1/4)V passes; U and V separately fail. Restoring R_(0,2)=(i/8)barR_(0,2) multiplies all degree-four traces by the same nonzero factor. This is a first-order obstruction to their claimed separate natural Bianchi completions, not an obstruction that first appears at beta^2. In conjunction with the proper local action-principle-to-BV lift used in the release, it rules out independent natural first-order superinvariants of the advertised form in this category. No quantum anomaly-cancellation criterion is needed for this conclusion.

For an independent physical control, the two five-point C+4h fixtures in verify_structure.py give the source read matrix

    [[8,0],[0,32]],   determinant=256,

on (U,V), whereas X8 gives (8,-8). The allowed line is again b=-a/4. These reads strip the common nonzero oriented exterior factor in each fixture. They do not claim to compute an unspecified full primitive K_U or K_V.

## Sources and reproducibility

URLs and SHA-256 values are in certificates/input-manifest.json. Existing third-party PDFs were read in place in the first-order folder; the two new listed papers were fetched into memory and hashed. No third-party PDF is stored in this folder. The source-obstruction and representation scripts use exact arithmetic; no derivative rank is inferred from a character count or from a sampled zero.
