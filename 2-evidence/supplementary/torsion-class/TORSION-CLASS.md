> **Editorial note (release, 18 November 2026).** Supplementary report by a Codex agent (brief: `BRIEF-torsion-class.md`), preserved as written. It proves first-order rigidity of the superspace deformation without assuming an action. Every flat, natural first-order I₈-type constitutive law is equivalent to λ times the standard one, and λ = 1 once the Bianchi source is fixed. This closes the former open item `open-torsion-class` for this category, and settles the geometric converse (`open-arbitrary-laws`) at first order. By-product (T4): the separate tr R⁴ and (tr R²)² Bianchi sources are obstructed; only the combination tr R⁴ − ¼(tr R²)², i.e. X₈, is admissible. The two analytical bridges flagged for review are the marked-leg extension of R5 to non-variational deformations (§3.1) and the detection of the cubic line by the standard four-point quartet (§4.3). **Independently audited** (`../../audits/AUDIT-torsion-class.md`: verified, with corrections that do not affect the claim); see claim O1-superspace-rigidity in `../../CLAIMS.yaml`. Replays by Claude (18 Nov 2026), all passing: verify_structure, verify_source_obstruction, verify_free_superalgebra, replay_rank_witnesses --tensors and check_complex_coordinates. Release edits: two script paths were made relative to this location, and local machine paths in two manifests were shortened.

# TORSION-CLASS

**Verdict: (a) rigidity proved.**

Every flat first-order I₈-type constitutive law in the natural, homogeneous category of the brief is equivalent, modulo β², to the standard law with the same characteristic-source coefficient. If that coefficient is allowed to vary, the classes form the line λ·standard. With the defining Bianchi identity fixed to dG₇ = ½G₄² + βX₈, λ is fixed to 1: the fibre contains one equivalence class.

This establishes T1–T3 and the first-order geometric converse. It removes the at-least-quartic hypothesis for these constitutive laws. It does not classify second-order arbitrary laws, or arbitrary four-form spinorial classes without the seven-form Bianchi identity and flatness.

The decisive new certificates are the free field-number complexes

| Field number N | Complex dimensions | Incoming rank | Outgoing rank | Middle cohomology |
|---|---:|---:|---:|---:|
| 2 | 14 → 17 → 18 | 8 | 9 | 0 |
| 3 | 31 → 101 → 195 | 27 | 73 | 1, detected by the standard quartet |
| 4 | 0 → 26 → 202 | 0 | 26 | 0 |

The cubic line is a class of the associated graded complex. It is **not** a second homogeneous superspace deformation. Its nonzero component quartet makes it unavailable to a component-trivial difference of two laws. This distinction is essential.

Prepared 18 November 2026, in work/torsion-class only. Public I8 and work/first-order were read-only inputs. No helper agents or copied third-party PDFs were used.

## 1. Category and proof dependencies

Set D₂ = K[β]/(β²), initially over the complex numbers. Reality gives the corresponding real statement because the standard class and all maps have real structures.

“Consistent” here means a flat deformation of the classical constrained superspace jet algebra, with the classical multiplet, as in the brief and released superspace theorem. Merely writing exterior Bianchi expressions with d² = 0 is insufficient: the release explicitly exhibits nonflat prescriptions already at first order.

Natural coefficients are homogeneous polynomials in intrinsic classical tensor jets. They contain no inverse physical fields, extra scales or noncovariant Chern–Simons primitives. The relevant weights are

    F: 1,    ρ: 3/2,    W: 2,    ∇a: 1,    ∇α: 1/2.

The β coefficient has relative weight six. Conventional frame/connection changes and natural flux substitutions preserving the Bianchi identities are allowed, exactly as in overview Definition 2.4.

Three complexes remain distinct throughout:

* Ordinary local BV functionals provide the released action classification and R5 detection theorem.
* Local coderivations of the proper component resolution describe possibly nonvariational equation/gauge/identity deformations.
* Natural physical tensor/spinorial complexes describe the superspace redefinitions used in T3.

The proof imports the released classical proper resolution, polynomial Euler detection R5, F1–F3, standard first-order existence and nonzero quartet, and the complete lowest-seven-form calculation. It adds the marked-leg argument below and the exact rank certificates. It does not infer natural superspace equivalence from a component normal-coordinate isomorphism. No source-normalized cubic descent formula is assumed; the existence and nonzero quartet of the standard class are the released inputs.

## 2. T1: the component map, including equivalences

The released order-three section “Covariant GSS laws and the first failed layer” already constructs the component reduction without an action. Here is its D₂ specialization.

Let A be the free body jet algebra, U the normalized constrained superspace algebra, and I = ker(A → U). Classical comparison and nilpotent lifting give surjectivity. Flatness gives

    I ∩ βA = βI.

Lift the classical CJS equation generators to E = E₀ + βE₁. Subtracting classical ideal representatives through the two nilpotent layers shows that their prolongations generate I. If Z₀E₀ = 0 is a classical identity, saturation writes Z₀E = βBE; hence (Z₀ − βB)E = 0. Strict positive-degree Koszul–Tate acyclicity lifts the full identity resolution. Residual body gauge parameters on the odd radial slice remain free, including local supersymmetry and all stages of the three-form gauge tower.

Thus an arbitrary flat law supplies a local degree-one coderivation deformation

    Q = Q₀ + βB,       [Q₀,B] = 0.

All operations use finite jets at a fixed weight. Odd radial reconstruction divides only by positive integers; nilpotent inverses are finite. The released covariant kinetic normalization removes positive linear equation operators by polynomial row changes. The physical representation and on-shell charges are therefore the classical 44 + 84 + 128 states.

A natural superspace substitution restricts to local body field, equation and identity changes. For the potential, its four-flux change ΔG₄ is closed modulo the classical equation ideal. The ordinary local characteristic cohomology in degree four vanishes: the classical normal jet resolution has Cauchy order at most four, so the bound H_char^p = 0 for 0 < p < 11 − 4 applies. Coordinate-independent constant forms have the wrong positive weight. Consequently

    jΔG₄ = d_H a₃   modulo I₀,

with a finite local a₃. The potential change C → C + βa₃ lifts to the proper resolution. This uses ordinary local primitives; it does not assert that a₃ is a natural superspace form. The distinction is precisely the issue addressed by T3.

The characteristic-cohomology input is Barnich–Brandt–Henneaux, [hep-th/0002245, Theorem 6.4](https://arxiv.org/abs/hep-th/0002245), including its coordinate-independent qualification. The CJS bound follows from the three-form normal resolution; the metric and gravitino blocks require no larger Cauchy order.

Thus the component map is defined on the equivalence classes in question and preserves locality and relative weight.

## 3. T2: nonvariational component rigidity

### 3.1 Marked-leg version of R5

Choose classical BV coordinates z with constant odd pairing ω₀ of ghost degree −1. The deformed coderivation need not preserve this pairing.

For a local evolutionary vector field B introduce a tangent copy u of every BV coordinate, with the same ghost number, parity and weight, and put

    M(B) = ∫ (ι_B ω₀)(u).

After integration by parts all derivatives may be moved off u. Nondegeneracy makes M a bijection between local evolutionary vector fields and local functionals linear in u, modulo total derivatives. It lowers ghost degree by one.

Let Q_f be the free part of Q₀. Because it is linear and preserves ω₀,

    (Q_f(z) + Q_f(u)) M(B) = M([Q_f,B]),

with graded contraction signs. This is an identity for the free differential; no doubled interacting theory or invariant deformed pairing is assumed.

At the first remaining valence, [Q_f,B_min] = 0. The physical contact of M(B_min) is the rooted contact of B_min, with its output lowered by the free state pairing. R5 applies to two free species with exactly one marked leg. Its polynomial kinetic modules are labelled before permutation invariants are taken, so marking changes neither those modules nor their soft-stratum depth estimates. The maximal resolution lengths remain 2, 2 and 4 for metric, gravitino and three-form. The proper soft-stratum inequality is 4s + k < 11s + k − 1; the completely soft inequality is 4n < 11(n − 1), n ≥ 3. The released complex three-point regular-sequence argument applies as well.

If the rooted physical contact vanishes, R5 makes the antifield-zero body of M(B_min) an Euler multiple plus a divergence. Its ghost-Euler/strict-KT argument then removes the remainder. Project the primitive onto degree one in u; the free differential, total derivative, weight and valence commute with this projection. Therefore

    B_min = [Q_f,H_min]

for a local polynomial H_min. Subtract the full [Q₀,H_min], then continue in valence. Formal valence completeness and the fixed derivative-weight bound justify the induction.

This proves the required coderivation version of “vanishing contacts imply local triviality.” It does not declare B Hamiltonian.

### 3.2 Ward and soft steps

The remaining F1–F3 arguments are rooted arguments and do not need an action.

Positive one- and two-point corrections are removed by the vacuum/kinetic normalization. At generic complex three-point momenta the diagonal supercharge image is maximal isotropic of dimension 24 in the 48-dimensional Clifford space. Its annihilator is a line. The generic ordered triple is a Lorentz orbit, so a scalar multiplier cannot carry positive momentum degree. The classical cubic has degree two; there is no degree-eight cubic correction. The exact oscillator ranks 24 and 32 at three and four points are checked in verify_structure.py.

At four points the Ward space is a line. The graviton reads 32s⁴, 32t⁴ and 32u⁴ exclude a denominator in its multiplier; degree eight makes that multiplier constant. The outgoing soft graviton identity also identifies root choices. Subtract this multiple of the standard deformation.

At every later first nonzero valence the rooted contact is local, gauge invariant in all legs and annihilated by the diagonal charges. F3's four-hard-leg tester and shift use these properties, not cyclicity of a deformed action. The remaining n − 4 legs are soft after rescaling; every 11D physical state has positive soft suppression beyond its spinor normalization. A degree-eight polynomial contact therefore vanishes for n ≥ 5. The marked R5 lemma removes it locally.

Hence

    H¹(Coder_loc, [Q₀,−])_(relative weight 6) = K[B_standard].

This is the nonvariational component statement, not an identification of this complex with ordinary BV cohomology.

### 3.3 Source calibration

For source βκX₈, the released protected magnetic test on M₈ × N₃ gives

    d_M(*d_M χ) = ±κX₈(R_M)

on the dressed pure-gravity background. Every natural weight-seven purely external correction to the seven-form vanishes there by index counting and the algebraic/differential Bianchi identities. The lower axion currents vanish. The released generic-channel regularization makes the two five-point reads +8 and −8, including exchanges.

Physical rooted transfer is invariant under the local changes above. Comparing with the standard representative therefore fixes its component coefficient to κ. In particular, a difference of two unit-source laws has zero ordinary component class.

The simple trace controls in verify_structure.py reproduce the source reads (8,0) and (0,32) for (tr R⁴, (tr R²)²). They are controls for the protected source calculation, not substitutes for the released dressed-tree argument.

## 4. T3: natural injectivity

### 4.1 Low seven-form equations

Subtract two laws with the same source and write g = ΔG₄, h = ΔG₇. The variation of the differential acting on classical G₇, whose first slot is (5,2), cannot enter vector degrees 0, 1 or 2.

The complete released h_(0,7) calculation permits its natural removal without a field-number assumption. Its physical coefficient space has one Wρ and three F²ρ covariants. The respective derivative tests are 4096 and the nonzero cubic minor

    550906865123328.

Our character calculation independently recovers these four covariants, and verify_structure.py rechecks the displayed minor. It does not claim to rerun the entire published contraction engine.

After setting h_(0,7)=0 the next equations are

    τh_(1,6) = 0,
    d_s h_(1,6) + τh_(2,5) = 0,
    d_0 h_(1,6) + d_s h_(2,5) + τh_(3,4) = Θ₂ g_(0,4).

Here Θ₂ is the classical membrane (2,2) slot of G₄. The first two equations place z = [h_(1,6)] in the physical spinorial complex, at coefficient weight four.

### 4.2 Complete finite spaces and exact ranks

Let R = K[s]/(sΓᵃs). The relevant Koszul modules are

    R_q = ⊕_j V_(0,j,0,0,q−2j),
    H_τ^(1,q) = ⊕_j V_(1,j,0,0,q−2−2j),
    H_τ^(2,q) = Θ₂ R_(q−2).

The finite ranges of j are the nonnegative ones. The membrane module has no extra annihilator: its two-form bilinear is nonzero on the dense pure-spinor orbit, and R is reduced. Its inverse on the image is a constant equivariant section on each finite representation space; it does not divide by a field or by a spinor bilinear.

The independent free on-shell tensor generators are

    ∇^j F: V_(j,0,0,1,0),   doubled weight 2+2j, even;
    ∇^j ρ: V_(j,1,0,0,1),   doubled weight 3+2j, odd;
    ∇^j W: V_(j,2,0,0,0),   doubled weight 4+2j, even.

Commutators and nonlinear equations replace omitted jets by higher-field terms. At fixed weight this filtration is finite. If P_n is the doubled-weight-n tensor algebra piece, the seven-form cochains are

    C^(p,q) = (H_τ^(p,q) ⊗ P_(2p+q))^Spin.

spinorial_counts.py computes the characters by exact Freudenthal recursion, Weyl alternation and representation-valued Newton identities. A separate binomial Hilbert product checks every weight/factor dimension. verify_structure.py checks the H_τ^(1,q) characters from the Koszul Euler character and the pure-spinor Hilbert numerator.

The complete central sectors are:

| N | Sectors and dimensions |
|---|---|
| 2 | F∇²F: 2; (∇F)²: 2; F∇W: 2; (∇F)W: 2; ρ∇ρ: 9 |
| 3 | F²W: 11; F²∇F: 28; Fρ²: 62 |
| 4 | F⁴: 26 |

There are no other sectors, including no linear sector. The total complex is 45 → 144 → 415.

The rank scripts use explicit polynomial representatives h_a = (sCΓ_ab s)v^b. Their integer contractions are evaluated at η = diag(+,-,+,-,+,-,+,-,+,-,+), s₀=s₇=1, with exact constrained physical jets. Exterior fermion products are polarized with their signs. Full central bases are certified by nonzero evaluation minors and the character upper bounds.

For p = 2147483629 the following nonzero minors certify the differential ranks:

| N | Incoming minor | Outgoing minor |
|---|---:|---:|
| 2 | 1421011723 (8×8) | 759310035 (9×9) |
| 3 | 2098416655 (27×27) | 1479119461 (73×73) |
| 4 | — | 2124886972 (26×26) |

The quartic domain minor is 2013904582. All row/column lists, basis patterns, fixtures, input hashes and evaluation arrays are saved. The incoming witnesses need only span 8 and 27 images; no unsupported claim of a complete incoming basis is made. Likewise an outgoing target basis is unnecessary for a nonzero minor.

verify_free_superalgebra.py retains every symmetric spinor coefficient and verifies the free superalgebra on nonzero admissible vectors in the irreducible modules DF, W, Dρ, DW and D²F. Equivariance and irreducibility promote these linear identities to universal ones. In the integer units used here, D=12Q and

    D_s² = −144(sCΓᵃs)∂a.

Thus the induced differential squares to zero in R. This universal identity, not a sampled zero, supplies the complex relation. check_complex_coordinates.py additionally recovers the incoming coordinates and verifies the evaluated compositions, catching normalization and fermion-sign mismatches.

Nonzero modular minors give characteristic-zero lower ranks. Therefore the quadratic cohomology is zero, cubic cohomology has dimension at most one, and quartic cohomology is zero. Every saved tensor evaluation has been independently recomputed by replay_rank_witnesses.py --tensors; all comparisons pass. No floating-point rank or fitted zero is used.

### 4.3 Detecting the cubic line

Normalize h_(0,7)=0 for the known standard inhomogeneous solution. Every component of its X₈ source has field number at least four. Hence its h_(1,6) is a homogeneous cycle through field number three.

Quadratic acyclicity removes its quadratic part by a full natural six-form redefinition, including that redefinition's higher-field terms. If its cubic class were also a boundary, remove it too. Then h_(1,6)=0 through cubic order.

Through that order the next equations would make h_(2,5) τ-closed and give

    d_s h_(2,5) + τh_(3,4) = Θ₂g_(0,4).

The membrane-module identity would make g_(0,4) spinorially exact through cubic order. A full natural three-form substitution would remove it. Howe–Tsimpis's G_(0,4)=0 theorem and algebraic reconstruction would then trivialize the geometric deformation through cubic order, leaving no four-point component contact. This contradicts the known nonzero standard R⁴ quartet.

Thus the standard cubic class is nonzero and spans the single possible cubic line.

Now let a homogeneous superspace difference have zero component class. Remove its quadratic h_(1,6). Its cubic class is c times the standard cubic class. Comparing their low-degree Bianchi equations and using the same reconstruction identifies its quartet with c times the nonzero standard quartet. Its component class is zero, so c=0. Remove the cubic boundary by a full natural six-form redefinition.

The remaining h_(1,6) starts at field number four. Quartic injectivity kills its class. No higher field number is possible at coefficient weight four. Remove its τ-exact remainder, so h_(1,6)=0 exactly.

This argument only compares the standard solution through cubic order. It does not mistake its full inhomogeneous seven-form correction for a homogeneous spinorial cycle.

### 4.4 Completing the natural redefinition

Now h_(2,5) is τ-closed, so

    h_(2,5) = Θ₂b_(0,3)   modulo a τ boundary.

The next Bianchi equation gives [g_(0,4)] = d_F[b_(0,3)]. Use the full natural substitution

    G₄ → G₄ − βdB₃,
    G₇ → G₇ − βG₄B₃,

and conventional frame/connection changes, to remove the four-form class. These preserve the Bianchi identities modulo β²; the change of connection inside βX₈ first matters at β².

The G_(0,4)=0 theorem of [Howe–Tsimpis, hep-th/0305129, §4, (40)–(53)](https://arxiv.org/abs/hep-th/0305129) then makes the geometry and G₄ classical to first order. Its reconstruction uses derivatives and constant representation-theoretic sections, preserving locality, weight, naturality and the field filtration. A remaining G₇ difference is a natural closed seven-form on the classical constrained algebra and may itself be subtracted under Definition 2.4.

Consequently the component map is injective on the admissible natural first-order laws. Together with T1, T2, standard existence and source calibration, this proves the verdict.

No vanishing of the entire nonlinear H_F^(1,6), and no separate H_F^(2,5) vanishing, was needed. The proof uses its filtered ranks and component detection on admissible laws.

## 5. T4: literature reconciliation

### Howe–Tsimpis and the physical coefficient restriction

[hep-th/0305129](https://arxiv.org/abs/hep-th/0305129) identifies four-flux deformations with H_F^(0,4)(phys) and discusses the three seven-form groups before (59), under an at-least-quartic assumption. The released h_(0,7) calculation and the quadratic/cubic/quartic argument above remove that assumption for the flat I₈-type laws of this task.

This does not identify unrestricted spinor-superfield cohomology with composite physical coefficients. The tables and maximal-propagation discussion in [Cederwall–Nilsson–Tsimpis, hep-th/0110069](https://arxiv.org/abs/hep-th/0110069), and the two-hook constraints in [Cederwall–Gran–Nilsson–Tsimpis, hep-th/0409107](https://arxiv.org/abs/hep-th/0409107), do not themselves compute the finite physical complexes used here.

[Cederwall, arXiv:1001.0112](https://arxiv.org/abs/1001.0112) gives a classical pure-spinor BV formulation. Its nonminimal inverse-η operators are not used as a locality/naturality comparison for arbitrary coderivations. [Tsimpis, hep-th/0407271](https://arxiv.org/abs/hep-th/0407271) supplies a useful weight-three Pontryagin-shift control: an ordinary local Chern–Simons primitive need not be a natural superspace primitive. No extra scale is introduced to turn that example into a weight-six deformation.

### Souères–Tsimpis (4.15): ordinary BV trivial

Use the signs of [arXiv:1612.02021](https://arxiv.org/abs/1612.02021): F=G₄⁽⁰⁾, H=G₇⁽⁰⁾, dH=−F²/2, and g=G₄⁽¹⁾. Their integrand is

    L′ = g(H + ½FC).

T1 supplies an ordinary local body primitive jg=d_Ha. The exact identity is

    d_Ha(H + ½FC)
      = d_H(aH + ½aFC) + a(d_HH + ½F²).

Thus its body functional is an Euler multiple plus a divergence, including the supercovariant fermion terms. Its proper first-order BV lift is trivial by the ghost/KT part of R5. In the convention jG₄=dC with C itself fixed as the component coordinate, jg=0 and the displayed body integrand vanishes directly.

This is a statement about its ordinary BV representative, not an assertion that every closed superspace eleven-form is naturally exact.

### Souères–Tsimpis (4.16)–(4.17): separate sources obstructed

Write U=tr R⁴ and V=(tr R²)². The paper conditionally proposes separate Weil primitives and explicitly associates the resulting candidates after (4.17) with seven-form Bianchi sources U and V.

In the natural flat category here, both separate Bianchi completions fail already at first order. For a source aU+bV, the (0,8) source is quartic in F. The complete h_(0,7) calculation first eliminates its quadratic Wρ class and then its three cubic F²ρ classes. Nonlinear terms raise field number, so they cannot evade that induction. The remaining lowest equation requires

    τh_(1,6) = (aU+bV)_(0,8).

A τ boundary vanishes on the pure-spinor cone. verify_source_obstruction.py uses the same split metric and pure spinor as above, with the sole independent flux component F_(0,1,6,8)=1. It verifies all eleven vector bilinears vanish and computes, in the explicitly specified stripped curvature units,

    tr R̄² = 48,
    tr R̄⁴ = 576,
    (tr R̄²)² = 2304.

The necessary relation is a+4b=0. U and V separately fail; U−¼V is the standard source. Restoring the common curvature normalization multiplies the degree-four traces by the same nonzero factor.

Thus the advertised separate natural superspace completions are obstructed, rather than independent classes removed only by quantum anomaly cancellation. The permitted combination is the standard one. The argument does not silently identify an arbitrary abstract Weil primitive with a flat natural constitutive law; for the advertised action candidates the paper itself makes that association, and the protected component source read supplies the corresponding ordinary-component control.

## 6. Replay and audit trail

The scripts and certificates are entirely in this folder. Python's standard library suffices for character counts, source obstruction and structural checks. Tensor contractions use NumPy integer arithmetic; the contraction engine bounds every intermediate, and replay checks the aggregate finite-sum/projection bound against signed int64. Modular elimination also stays within proven int64 bounds.

Run with bytecode disabled, especially because two helper modules/data sources are imported or read from the public archive:

    python -B scripts/replay_rank_witnesses.py --tensors
    python -B scripts/check_complex_coordinates.py
    python -B scripts/verify_free_superalgebra.py
    python -B scripts/verify_structure.py
    python -B scripts/verify_source_obstruction.py

The full character reconstruction is:

    python -B scripts/spinorial_counts.py
    python -B scripts/seven_form_sectors.py

Saved bases make the three seven_*_probe.py scripts and seven_cubic_incoming.py replay their witnesses without repeating their basis searches. The cached character filename physical-jet-characters.partial.json is historical: its recorded contents run through doubled weight 11, and spinorial-counts.json records the completed counts.

The principal certificate files are:

* seven-quadratic-basis.json, seven-quadratic-incoming.json, seven-quadratic-rank.json, seven-quadratic-evaluations.npz;
* seven-cubic-basis.json, seven-cubic-incoming.json/.npz, seven-cubic-rank.json, seven-cubic-evaluations.npz;
* seven-quartic-basis.json, seven-quartic-rank.json, seven-quartic-evaluations.npz;
* free-superalgebra.json, complex-coordinate-checks.json, spinorial-counts.json, seven-form-sectors.json;
* source-obstruction.json, structural-checks.json and input-manifest.json.

input-manifest.json records URLs, SHA-256 values and paths of the read-only inputs. Existing literature PDFs were read in place in work/first-order/inputs; the additional papers were fetched into memory and hashed. No third-party PDF is present here.

The working notes preserve the derivation and earlier conditional stages. This report supersedes their provisional “remaining rank” language. No error affecting a released mathematical claim was found.
