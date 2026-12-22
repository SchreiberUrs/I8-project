# Two-loop stage 1: can a quantum anomaly cancel the order-three I8 obstruction?

**Verdict and recommendation (17 November 2026): OPEN.** Conditional on the audited classical theorem and its specified local category, a cancellation requires the renormalized pure-supergravity two-loop breaking to represent the negative of the order-three obstruction, with the M-theory-normalized coefficient. The loop/derivative counting permits this, but neither four-point two-loop amplitudes, odd-dimensional nonchirality, nor published global/parity-anomaly cancellation results decide it. I found no published calculation or theorem that establishes or excludes the required class. **Proceed to a bounded comparison-and-projection study, then a projected anomaly computation if that comparison succeeds.** A promising conditional reduction has only five cubic two-loop graph shapes in the minimal twisted theory; it is not yet a computation of the physical anomaly. Do not begin with the complete two-loop ten-particle amplitude. Q1 and Q5 have established answers subject to explicit conventions; Q2 establishes the scope of the literature but leaves the target open; Q3 and Q4 supply argued conclusions and a costed route with explicit failure gates.

This is a formulation and feasibility report, not an independent re-audit of the classical theorem or a two-loop calculation. “Established” below means a derivation under stated premises or a scoped published result; “argued” means a structural inference or design; “open” identifies a missing theorem or computation. All finite computations here use integers or rational numbers. No helper agents were used. The public `I8/` release was read only.

## Q1. Precise formulation

**Verdict: ESTABLISHED counting and consistency condition, conditional on the specified effective-field-theory expansion; OPEN comparison between the full local anomaly and the audited residue functional.**

### 1. The local quantum question

Work perturbatively near flat eleven-dimensional spacetime, on a contractible chart, with the CJS graviton, three-form and Majorana gravitino, their fixed asymptotic states, and no boundaries, branes or new massless fields. Keep diffeomorphism, local Lorentz, local supersymmetry and three-form gauge symmetries together. The latter is reducible: its two-form ghost has a one-form ghost-for-ghost and a scalar next-stage ghost. The commuting supersymmetry ghost, all required antifields and the open-algebra terms are essential. An explicit classical component master action is available in [Michishita, 1606.08171](https://arxiv.org/abs/1606.08171). It is a starting point, not a quantum non-anomaly theorem.

Write the initialized local BV deformation as

\[
 S_{\mathrm{cl}}(\beta)=S_0+\beta S_1+\beta^2S_2+\beta^3S_3+\cdots,
 \qquad s_0=(S_0,-).
\]

The lower equations give

\[
 s_0S_1=0,\qquad s_0S_2=-\tfrac12(S_1,S_1),\qquad
 \mathcal O=(S_1,S_2),\qquad s_0\mathcal O=0.
\]

The last equality follows from the graded Jacobi identity, modulo a spacetime divergence. The classical extension would require \(s_0S_3=-\mathcal O\). The project's theorem excludes that equation in its admissible local category.

A genuine perturbative local anomaly is a Wess-Zumino consistent class

\[
 [\mathcal A_2]\in H^{1,11}_{18}(s_0\mid d).
\]

Here 1 is ghost number, 11 is form degree, and 18 is *relative* Planck/derivative weight above the two-derivative theory. The corresponding bosonic action-counterterm degree is 20, for example \(D^{12}R^4\); ghost and antifield terms carry their own engineering weights. The coefficient complex must include field-dependent transformations, equations-of-motion terms and divergences. A local breaking \(s_0B+dC\) is removable by a local counterterm/canonical change and is not the anomaly being asked for. The general cohomological framework is explained in [Barnich-Brandt-Henneaux, hep-th/0002245](https://arxiv.org/abs/hep-th/0002245); its Yang-Mills classifications do not themselves compute this 11D group.

One should distinguish three objects:

1. A regularized or Wilsonian quantum action obeys a regulated quantum master equation, conventionally \(\tfrac12(W,W)-i\hbar\Delta_{\rm reg}W=0\), with the appropriate scale-dependent bracket/Laplacian if modes have been integrated out.
2. The renormalized 1PI functional obeys a Slavnov identity. Its failure is represented by a local insertion once lower identities have been restored and the quantum action principle applies.
3. Connected on-shell Ward violations are matrix elements of that insertion, including its classical attachments. They need not be polynomial functions of external momenta.

An unregulated expression such as \(\Delta S_0=0\), inferred by discarding coincident-point distributions, does not establish quantizability. Conversely, inserting \(i\hbar\Delta\Gamma\) into the ordinary 1PI Slavnov identity would mix two descriptions.

### 2. Fractional powers of hbar and all diagram classes

Fix the gravitational coupling, subtraction scale and external-field normalization when counting powers of \(\hbar\). Absorb a fixed numerical conversion in \(b\) and write

\[
 \beta=b(\hbar\kappa^2)^{2/3},\qquad t=\hbar^{1/3}.
\]

A graph with \(L\) actual loops and total integer beta exponent \(N\) has relative quantum order \(\hbar^{L+2N/3}\), or \(t^{3L+2N}\). At the requested order,

\[
 3L+2N=6\quad\Longrightarrow\quad (L,N)=(0,3),(2,0).
\]

Common overall external-state/tree powers have been factored out; “order hbar squared” is a relative order. This bookkeeping remains meaningful as a formal expansion in \(t\), although the matched Wilson coefficients need not be analytic in \(\hbar\) itself.

| Sector | Relative hbar order | At weight 18/order hbar squared? |
|---|---:|---|
| Tree with one order-three vertex | 2 | Yes; includes its gauge/antifield completion |
| Tree with one \(S_1\) and one \(S_2\) vertex | 2 | Yes, with arbitrary CJS dressings |
| Tree with three \(S_1\) vertices | 2 | Yes, wherever the arity permits |
| Pure two-loop CJS diagrams | 2 | Yes; include all species and gauge-fixing ghosts |
| One loop with no beta insertion | 1 | Lower order |
| One loop with one \(S_1\) insertion | \(5/3\) | Lower order, not order 2 |
| One loop with total beta exponent 2 | \(7/3\) | Higher order |
| One loop with total beta exponent \(3/2\) | 2 | Absent in the integer-beta expansion |

“Pure two-loop” includes connected reducible graphs whose two loops lie in different subgraphs. It does not mean only 1PI diagrams. The one-loop-by-one-loop factorization sector must not be omitted.

There is a second, equivalent dimension count in a mass-independent scheme:

\[
 r=9L+\sum_v r_v,\qquad d=2+r,
\]

where \(r_v\) is the relative weight of a local insertion. For an unrestricted one-length expansion, a one-loop contribution at \(r=18\) needs total insertion weight 9. The project's low-weight classification excludes a nontrivial such insertion on its branch, after transporting local field redefinitions; in particular the apparent weight-three \(C\wedge G_4\wedge p_1\) deformation is locally removable there. This statement concerns physical couplings, not every intermediate regulator counterterm. Other higher-weight M-theory vertices need not be integer powers of beta, but cannot simply be added to this count without complementary lower weights. The project's one-length theorem addresses the classical possibilities.

**Counterterms remain part of the answer.** For a renormalization counterterm carrying quantum order \(k_v\), count

\[
 L+\sum_v k_v+\frac23\sum_v N_v=2.
\]

This includes a one-loop graph with an order-hbar counterterm, trees with two order-hbar counterterms, and trees with an order-hbar-squared counterterm, as well as source, gauge-fixing and external-leg contributions. In ordinary dimensional regularization around odd dimension, integer-propagator one-loop integrals have half-integer gamma-function arguments rather than logarithmic UV poles; many minimal-subtraction forests therefore vanish. That simplification must be demonstrated in the chosen prescription. It does not justify dropping finite symmetry-restoring terms, evanescent operators, or BRST-source terms in an unspecified scheme.

There is no contradiction with papers calling the \(R^4\) coefficient a “one-loop” result. A cutoff calculation can contain \(\hbar\kappa^2\Lambda^3R^4\); setting \(\Lambda\sim\ell_p^{-1}\) and matching to M-theory reorganizes its order to \(\ell_p^6\). Compactification also introduces radii. These are matched local coefficients, not the scale-free loop expansion at fixed subtraction scale. Including both a matched \(R^4\) vertex and its already absorbed power-divergent contribution would double count. Logarithms at weight 18 may occur and must be retained, but do not create an integer \(N=3/2\) vertex.

### 3. The actual cancellation equation

For the pure theory write \(\Gamma=S_0+\hbar\Gamma_1+\hbar^2\Gamma_2+\cdots\), including local counterterms and antifield sources. At the first possibly anomalous two-loop order the relevant expression is

\[
 \mathcal S(\Gamma)\big|_{\hbar^2}
 =s_0\Gamma_2+\tfrac12(\Gamma_1,\Gamma_1)
 =\mathcal A_2
\]

in a convention where \(\mathcal A_2\) denotes the local breaking insertion. Neither \(\Gamma_1\) nor \(\Gamma_2\) is generally local. The *sum* is constrained to be local after lower-order restoration. Absence of a local physical weight-nine counterterm does not set the nonlocal \(\Gamma_1\) to zero. The term \((\Gamma_1,\Gamma_1)/2\) is compulsory. Lower-order consistency, including mixed sectors where relevant to the whole theory, is a premise, not a consequence of four-point finiteness.

Strip the common \(\hbar^2\kappa^4\) factor and define \(\widehat{\mathcal A}_2\) in the same units as \(\mathcal O\). The degree-six coefficient of the full Slavnov identity is then

\[
 b^3\mathcal O+\widehat{\mathcal A}_2+s_0B_{18}=0,
 \qquad
 \boxed{[\widehat{\mathcal A}_2]=-b^3[\mathcal O].}
\]

The sign here defines the breaking convention; it must be transported through the amplitude and kinetic conventions, not inferred from a modular residue. This is an anomaly-cancellation mechanism in the deformation-theoretic sense. It is not established by analogy with a familiar Green-Schwarz factorization polynomial. A nonzero class allowed by Wess-Zumino consistency need not have a nonzero loop coefficient.

**A logical constraint on Q4:** accepting the classical BV obstruction means that \([\mathcal O]\ne0\) in the same admissible local complex. Thus proving that the *whole* \(H^{1,11}_{18}\) vanishes is not compatible with that premise. An exclusion must instead establish zero quantum coefficient, exclude the class from a demonstrably restricted realizable quantum sector, or show that the two problems use different counterterm categories and resolve that difference.

### 4. How it would enter the ten-point test

The audited classical relation is \(P-DT_3=0\). The source \(P\) comes from five-by-seven sewing. The 430-dimensional allowed upper space contains *Ward-closed* nine-leg tensors. A rational/integer separating functional \(\Lambda\) annihilates its whole image and has nonzero source pairing, with the universal certificate fingerprint \(950\pmod{1009}\). The 262 measurement rows are not a classification of all anomalies.

For quantum purposes first construct a map \(\mathfrak R\) from the local BV insertion to the appropriate connected anomalous Ward identity: include lower-arity insertion components, antifield/source terms and classical attachments. Separate channels at generic transverse momenta, take the prescribed two-parameter coefficient, strip the charges and slopes, and only then specialize. If this map descends to the required quotient, cancellation implies

\[
 b^3\Lambda(P)+\Lambda\mathfrak R(\widehat{\mathcal A}_2)=0.
\]

This is necessary. It is sufficient only if the relevant anomaly/obstruction quotient is proved to be detected completely by that functional, or if an explicit local \(B_{18}\) solving the full equation is constructed.

The comparison has not been proved here or by the cited classical audit. A polynomial ten-point contact has zero residue. A local anomaly can nevertheless contribute through lower insertion vertices and their propagator attachments. An anomalous nine-point loop daughter is not automatically in the classical 430-dimensional Ward-closed domain. Moreover loop amplitudes have logarithms and thresholds, not only the rational simple poles used in the tree proof. One must extract the local breaking before applying a polynomial residue construction, or derive a valid generalization. Direct substitution of fully isotropic momenta into a massless loop integral is invalid: it can make UV-sensitive integrals scaleless and erase the signal together with IR information.

## Q2. Literature: results, scope and higher-point relevance

**Verdict: ESTABLISHED results with the scopes below; OPEN requested anomaly. No deciding published result was found.** Searches covered the specified amplitude papers, local BRST/supersymmetry anomalies, odd-dimensional gravitino/C-field anomalies, regularization, pure-spinor amplitudes, and twisted quantization, including the 2026 Wang-Williams version. This is a scoped negative search result, not a proof that no relevant paper exists.

| Primary source | Result and scope | What it says about the present test |
|---|---|---|
| [Bern-Dixon-Dunbar-Perelstein-Rozowsky, hep-th/9802162](https://arxiv.org/abs/hep-th/9802162), eqs. (4.2)-(4.3), sec. 5 | Two-loop four-particle maximal-supergravity amplitude from cuts; nonzero logarithmic divergence in 11D. Their sewing formula extends to 11D despite the absence of 11D super-Yang-Mills. | Four-point supersymmetric structure, not a nonlinear all-multiplicity Slavnov calculation. No ten-point anomaly coefficient. |
| [Deser-Seminara, hep-th/9812136](https://arxiv.org/abs/hep-th/9812136) and [hep-th/0002241](https://arxiv.org/abs/hep-th/0002241), introduction and counterterm discussion | Construct four-particle local **linearized** invariants by localizing tree amplitudes; include graviton and three-form bosonic channels. Extra derivatives give a two-loop counterterm candidate. | Broader field content than four gravitons, still four particles. A ghost-zero invariant is not a ghost-one anomaly or a full nonlinear completion. |
| [Green-Gutperle-Vanhove, hep-th/9706175](https://arxiv.org/abs/hep-th/9706175) | Compactified one-loop four-graviton amplitudes; torus dependence and duality fix a renormalized local \(R^4\) contribution. | Fixes low-energy matching data. Does not establish the local supersymmetry identity for arbitrary multiplicity. |
| [Green-Kwon-Vanhove, hep-th/9910055](https://arxiv.org/abs/hep-th/9910055) | Two-loop four-graviton amplitude on a two-torus, including its comparison with type-II perturbative/nonperturbative terms. | Compactification and subtraction information; not the uncompactified ten-point breaking. |
| [Green-Vanhove, hep-th/0510027](https://arxiv.org/abs/hep-th/0510027) | Two-loop compactified analysis and duality determine the protected \(D^6R^4\) coefficient; source terms in modular differential equations involve lower coefficients. | Supports the order-two normalization check. Such a source equation is not evidence for a bulk supersymmetry anomaly. |
| [Green-Russo-Vanhove, hep-th/0610299](https://arxiv.org/abs/hep-th/0610299) and [0807.0389](https://arxiv.org/abs/0807.0389) | Non-renormalization arguments and the low-momentum two-loop four-graviton expansion through \(S^6R^4\), on a circle/two-torus; modular Poisson equations and string matching. | Reaches the derivative order of interest at four points. Does not determine higher-point local Ward violations. |
| [Anguelova-Grassi-Vanhove, hep-th/0408171](https://arxiv.org/abs/hep-th/0408171) | Covariant pure-spinor superparticle one-loop computations, including \(C\wedge X_8\), and tree-level checks. | A relevant five-field characteristic coupling is visible beyond four gravitons. Its one-loop origin/matching does not compute the two-loop class. |
| [Chester-Pufu-Yin, 1804.00949](https://arxiv.org/abs/1804.00949), eqs. (1.1)-(1.3), fn. 9 | Lists protected M-theory amplitude coefficients and independently recovers \(R^4\) from ABJM data. | Supplies the absolute amplitude target in Q5. The displayed four-point form already imposes the corresponding Ward identity. |
| [Aggarwal et al., 2506.16391v3](https://arxiv.org/abs/2506.16391v3), March 2026 | Corrected four-point NSNS/RR reduction checks find agreement between the 11D correction and type-IIA one-loop amplitudes. | Further low-arity evidence, not a deciding theorem. Earlier-version mismatch claims are superseded. |
| [Michishita, 1606.08171](https://arxiv.org/abs/1606.08171) | Classical component BV action includes equation-of-motion-dependent closure. | Gives the interacting differential needed for an anomaly calculation beyond four points; no quantum result. |
| [Barnich-Brandt-Henneaux, hep-th/0002245](https://arxiv.org/abs/hep-th/0002245) | Local BRST tools relating anomalies, counterterms, descent and consistent deformations. | Method applies; the review's detailed gauge-theory classifications cannot be asserted for full CJS without additional work. |
| [Brandt, hep-th/9306054](https://arxiv.org/abs/hep-th/9306054), [hep-th/9609192](https://arxiv.org/abs/hep-th/9609192) | Formulation-dependent local anomaly/cohomology results for 4D \(N=1\) supergravity, with specified matter/gauge multiplets; nonminimal formulations can admit supersymmetry-anomaly candidates. | Refutes a universal shortcut from “supersymmetry” to absence. These are not 11D classifications. |
| [Brandt, 1303.6211](https://arxiv.org/abs/1303.6211) | Primitive supersymmetry-algebra cohomology through dimension eleven. | Useful algebraic input; not local interacting \(H^{1,11}_{18}(s_0\mid d)\) with the CJS fields. |
| [Papadimitriou, 1902.06717](https://arxiv.org/abs/1902.06717) | Four-dimensional conformal-supergravity Wess-Zumino analysis ties Q-supersymmetry anomalies to R-symmetry anomalies. | Background/source symmetries and field content differ. No inference that an analogous 11D class exists or vanishes. |
| [Fröb-Imbimbo-Risso, 2107.03401](https://arxiv.org/abs/2107.03401) | A new-minimal-supergravity supersymmetry cocycle becomes exact when antifields are admitted, requiring a deformation of BRST rules. | Shows why apparent on-shell or fields-only violations must be tested in the full equivalence category. Does not remove the audited 11D obstruction. |
| [Alvarez-Gaumé-Della Pietra-Moore, *Anomalies and odd dimensions*](https://doi.org/10.1016/0003-4916(85)90383-5) | Relates odd-dimensional fermion effective actions, Chern-Simons terms and anomalies. | Odd dimension does not remove every anomaly issue. Determinant/parity phenomena must be distinguished from local interacting supersymmetry. |
| [Witten, hep-th/9609122](https://arxiv.org/abs/hep-th/9609122), secs. 4-5 | Shifted C-field quantization and the gravitational correction make the Chern-Simons/gravitino phase well defined on the stated global backgrounds. | Global sign/flux consistency, not a two-loop local supersymmetry Ward-identity calculation. |
| [Freed-Hopkins, 1908.09916](https://arxiv.org/abs/1908.09916), Thm. 2.2 | Trivializes the combined Rarita-Schwinger and C-field parity anomaly theory on the appropriate pin backgrounds. Metric and C-field are backgrounds in the determinant analysis. | Strong global/parity result. It does not classify the full interacting supersymmetry BRST anomaly or compute the ten-point functional. |
| [Siegel, *Inconsistency of supersymmetric dimensional regularization*](https://doi.org/10.1016/0370-2693(80)90819-9), 1980; [Stöckinger, hep-ph/0503129](https://arxiv.org/abs/hep-ph/0503129) | Naive DRED has algebraic inconsistencies; a consistent formulation with a quantum action principle exists and permits actual tests of supersymmetry preservation. | Neither a blanket prohibition on DRED nor an automatic 11D non-anomaly theorem. |
| [Bern et al., 1507.06118](https://arxiv.org/abs/1507.06118) | In 4D gravity, evanescent fields/operators alter two-loop UV divergences while the appropriately renormalized physical comparison can remain unchanged. | A concrete warning about interpreting a UV pole or regulator discrepancy as an anomaly. It does not demonstrate an 11D effect. |
| [Raghavendran-Saberi-Williams, 2111.03049](https://arxiv.org/abs/2111.03049), Thm. 1.4 | Interacting minimal-twist BV model on \(\mathbb R\times\mathbb C^5\); one-loop finite anomaly-free quantization. Its additional cubic interaction allows higher loops. | A simpler candidate laboratory, with higher-point content. The theorem is not two-loop absence. |
| [Hahner-Saberi, 2304.12371v2](https://arxiv.org/abs/2304.12371v2), sec. 5 | Recovers interacting Cederwall supergravity and its twists geometrically; provides a pure-spinor lift of minimal-twist interactions and proves the maximal-twist identification in that formulation. | Stronger than free-multiplet agreement. Still not a renormalized quantum comparison carrying this \(I_8\) obstruction and its test. |
| [Wang-Williams, 2407.08667v3](https://arxiv.org/abs/2407.08667v3), 2026, Thms. 1.1-1.2, Prop. 3.23, App. A.10 | Topological-holomorphic UV finiteness; odd-loop anomaly vanishing for one topological direction, all-loop vanishing for more than one; local anomaly graph constraints. | Minimal 11D twist has one topological direction: the theorem expressly leaves two loops available. Q4 derives a small graph inventory from its constraint. |
| [Hahner-Paquette-Raghavendran, 2506.02246](https://arxiv.org/abs/2506.02246) | Higher/non-strict residual symmetry actions in the two twists. | Relevant to comparison maps and transferred symmetry, not an anomaly coefficient. |

For orientation, the nonzero 11D pole in BDDPR eq. (4.3), in their coupling-stripped tree convention, is

\[
 \left.M^{(2)}_4\right|_{\rm pole}
 =\frac{\pi}{48\epsilon(4\pi)^{11}\,5791500}
 \bigl[438(s^6+t^6+u^6)-53s^2t^2u^2\bigr]
 \left(\frac\kappa2\right)^6 stu\,M^{\rm tree}_4.
\]

The degree-eight tensor \(stu M^{\rm tree}_4\), multiplied by six powers of Mandelstam variables, has degree twenty. This is evidence of nonrenormalizability at the required weight, not a Ward violation. Its scalar coefficient cannot be substituted for \(\Lambda\mathfrak R(\mathcal A_2)\).

The characteristic term needed for M5-brane anomaly inflow has a different role from a bulk 11D local supersymmetry anomaly. Brane and Hořava-Witten boundary anomalies likewise do not answer the boundary-free problem. None of the references above supplies the missing ten-point comparison or the required loop coefficient.

## Q3. Structural arguments

**Verdict: ARGUED against a generic anomaly, but OPEN in this class. No available structural argument proves zero, and no positive argument computes a nonzero coefficient.**

### 1. Regularization is part of the problem

A two-loop prescription must specify the treatment of the eleven-dimensional Clifford algebra, the Majorana gravitino, the eleven-index epsilon tensor in the Chern-Simons term, the reducible gauge ghosts, antifields, and evanescent terms. Ordinary dimensional regularization continues momenta to \(11-2\epsilon\) dimensions but does not by itself explain how all eleven-dimensional Fierz and epsilon identities coexist with that continuation. DRED retains a fixed spin/state algebra while continuing loop momenta; its consistency requires a specified algebra, rather than freely combining dimension-specific identities with continued contractions. A pure-spinor or BV description makes supersymmetry more manifest but still needs a regulator and a treatment of coincident vertices and the measure.

The practical standard is not that every bare regulator identity hold exactly. It is that a quantum action principle apply and that all local breakings be removable by admissible local counterterms. [Siegel](https://doi.org/10.1016/0370-2693(80)90819-9) and [Stockinger](https://arxiv.org/abs/hep-ph/0503129) explain why neither naive DRED identities nor a blanket rejection of DRED suffices. I found no constructed, checked regulator with a proof of the full interacting CJS Slavnov identity at two loops and arbitrary multiplicity. That absence from this survey is not a proof that such a regulator cannot exist.

Power divergences, finite symmetry-restoring counterterms, and evanescent contributions must be distinguished from a nontrivial anomaly. A finite term can arise from an evanescent numerator times a UV pole. Conversely, a large two-loop pole can multiply a perfectly invariant operator. Four-dimensional examples in [Bern et al., 1507.06118](https://arxiv.org/abs/1507.06118) establish the need for this distinction, without predicting its eleven-dimensional answer.

### 2. What cuts do and do not establish

On a generalized cut, the loop integrand factorizes into lower amplitudes summed over a complete intermediate multiplet. If the lower amplitudes, state sums and regulator obey the relevant identities, applying the linear asymptotic supercharge to all external legs gives zero: the internal charges cancel across the cut. This gives a strong check of the cut data, including high multiplicity. It is conditional on the lower-loop Ward identities and the continued-dimensional prescription.

A construction from strictly integer-dimensional cuts can miss rational terms and evanescent contributions. A cut-free rational expression need not be a local contact: it can have factorization poles whose residues depend on lower-point data. Only after all factorization channels, lower amplitudes, possible rational terms, the regulator, locality and the EFT power bound have been fixed does the remaining ambiguity reduce to local counterterms in the chosen expansion. Thus the answer to "is the remaining ambiguity exactly local counterterms?" is **yes under those additional reconstruction hypotheses; not merely from vanishing ordinary cuts**. Sufficiently complete dimensionally regulated cuts, retaining the needed orders in epsilon, are stronger than four-dimensional or strictly eleven-dimensional cuts.

Even an integrand-level Ward variation that is a loop-momentum derivative needs a regulator: its integral can acquire a UV boundary term. Setting scaleless integrals to zero at the fully isotropic point is especially unsuitable for finding such a term. A cohomologically nontrivial local breaking is compatible with all the ordinary discontinuities being supersymmetric. This is why a cuts-only projected zero would not decide the problem.

### 3. Four points do not control nonlinear consistency

At four points maximal supersymmetry organizes the allowed amplitude into a universal superkinematic tensor, often written using \(\delta^{16}(Q)\), times a symmetric scalar function. This statement constrains a supersymmetric answer; it is not a proof that an arbitrary regulated answer has that form. The BDDPR construction supplies strong four-point evidence. It does not imply that the nonlinear Ward identities involving higher-point vertices, the open gauge algebra and antifields are restored.

A cocycle can start at higher field order, or have lower components whose connected insertion first pairs nontrivially with this particular residue at ten legs. The project's ten-leg detector is not a theorem that every possible anomaly first appears at ten legs. One must compute or constrain all lower insertion components needed to dress that detector. Extending a four-particle \(D^{12}R^4\) polynomial is a different problem from evaluating a ghost-one breaking.

### 4. The strongest negative and positive cases

**Against a nonzero coefficient:** the real, nonchiral eleven-dimensional multiplet has no ordinary perturbative chiral gauge/gravitational anomaly polynomial of the familiar even-dimensional type. An eleven-dimensional ordinary descent would require an invariant 13-form, absent among polynomials built solely from the usual even-degree curvatures. Known four-particle quantum amplitudes fit supersymmetry; cut data can be organized in complete multiplets; the known C-field/gravitino global consistency problem has a successful resolution. Together these are substantial reasons to suspect that a suitable renormalization prescription restores the local identity. But the polynomial argument does not classify antifield-dependent supersymmetry cocycles, mixed descents involving potentials, or the full interacting local BRST group. Global/parity consistency is a different assertion. There is no demonstrated Adler-Bardeen-type one-loop-exact theorem applicable to the present class.

**For the possibility:** conditional on the classical audit, there already is an admissible nonzero obstruction class at the correct weight. Two-loop power counting lands precisely there. The physical quantum identity has room for the opposite local breaking, and neither four-point data nor conventional chirality arguments detect all its components. If the classical theorem, local EFT assumptions and exact M-theory supersymmetry all hold together in the same category, cancellation is a natural compatibility requirement. That is an inference from several premises, not independent evidence that pure CJS loops supply the coefficient. A failure of any comparison premise, an audit error, or an incomplete assumed local expansion would be alternative explanations.

The most informative intermediate result is from twists. The minimal twist lives on \(\mathbb R\times\mathbb C^5\); [Wang-Williams, v3](https://arxiv.org/abs/2407.08667v3) excludes odd-loop anomalies with one topological direction but does **not** exclude two loops. Their all-loop result requires more than one topological direction and applies to the corresponding maximal-twist setting. A twist can kill a nonzero untwisted class. Therefore an anomaly-free maximal twist excludes this mechanism only if its map detects \([\mathcal O]\), with the relevant quantum comparison established. No such detection result was found for this obstruction. The historical E510 note in the public research log already identified the odd-loop theorem and this detection caveat; this report does not claim that observation as new.

The interaction comparison is more advanced than the original conjectural presentation alone suggests: [Hahner-Saberi, 2304.12371v2](https://arxiv.org/abs/2304.12371v2) treats interacting supergravity and its twists. The remaining issue here is the **normalized, renormalized map of this specific obstruction and detector**, including residual supersymmetry and local counterterm equivalence. It would be inaccurate to reduce the literature to an unproved free-field identification.

## Q4. Cheapest decisive computation and honest cost

**Verdict: ARGUED feasible as a bounded comparison study; OPEN whether the reduced computation decides the physical problem. Recommend a 5-10 expert-day initial gate, followed by a small twisted tensor pilot if the gate succeeds. A full component fallback is substantially more expensive and has no reliable machine-time estimate yet.**

### 1. What counts as a decisive output

The first target is the scalar

\[
 q_2=\Lambda\mathfrak R(\widehat{\mathcal A}_2)
\]

in exactly the same normalization as \(q_{\rm cl}=\Lambda(P)\). A certified \(q_2=0\), with a valid physical comparison, excludes cancellation of this obstruction because \(q_{\rm cl}\ne0\). A nonzero value establishes a detected quantum anomaly only after proving that admissible exact counterterms map to zero. Matching

\[
 q_2=-b_{\rm M}^3q_{\rm cl}
\]

is necessary for M-theory cancellation. It establishes the full cancellation only if the relevant quotient is one-dimensional and completely detected, or the residual class is explicitly shown exact. A nonzero but incorrectly normalized value, or a component transverse to \([\mathcal O]\), gives a negative answer to full cancellation even if the single projection looks promising.

### 2. Gate A: make the detector a quantum cohomology pairing

This is cheaper and more urgent than a loop integral. The deliverable is a written map and finite calibration examples, not merely a new tensor enumeration.

1. Fix the local BV category: covariant representatives versus potentially noncovariant intermediate counterterms, canonical transformations, equations-of-motion equivalence, total derivatives, and the treatment of evanescents. State exactly why it is the same category as the audited obstruction, or prove the necessary comparison.
2. Define the connected insertion map \(\mathfrak R\), including the lower anomalous Ward identities, three-form ghosts, supersymmetry-ghost component, LSZ terms and the classical attachments that generate the selected poles. Prove that a local exact breaking maps to the classical removable upper space, or replace that space by the correct one and recheck the separator.
3. Reproduce the known classical source and its annihilated upper image in these conventions. The existing 430 columns are a useful calibration dataset, not a basis for quantum anomalies. Keep the two transverse channel parameters until the residue has been separated; only then specialize to the audited isotropic configuration.
4. Calibrate the absolute map from the normalized four-point \(R^4\) coefficient to the project's quintic source parameter and hence to \(P\). Transport all propagator, ghost, epsilon and orientation signs. The modular fingerprint alone cannot do this.

**Cost estimate:** 5-10 expert working days for a focused attempt using the existing certificates, BV action and residue definitions. This is a planning estimate, not a measured execution time or a promise of a proof. Modest rational linear algebra should fit a workstation if the existing extremal reduction survives. Stop this gate with a precise obstruction if one cannot establish the map; do not purchase a large loop computation on the assumption that the map exists.

### 3. Cohomology route: a restricted quotient, not a vanishing theorem

Construct, after a justified filtration/projection, the relevant pieces of

\[
 C^0_{18}\xrightarrow{s_0}C^1_{18}\xrightarrow{s_0}C^2_{18}
\]

modulo divergences, with antifield descent included. Compute \(\ker(s_0:C^1\to C^2)/\operatorname{im}(s_0:C^0\to C^1)\) only as far as necessary to control the detector. On-shell spinor-helicity expressions can help reduce the state tensors but do not replace the missing antifield completion. A filtration or spectral-sequence calculation needs a completeness argument for the omitted terms and any differentials that can affect the class.

Finding a one-dimensional detected quotient would turn a single nonzero scalar into a useful class comparison. Finding additional classes would tell us what extra observables are needed. Merely evaluating candidate expressions on the 262 classical rows cannot prove completeness or establish one-dimensionality. The known obstruction rules out an honest proof that the entire same local group is zero.

For scale, a raw ten-particle state tensor has \(256^{10}=1,208,925,819,614,629,174,706,176\) entries before symmetries. Even distributing twenty formal derivatives over ten factors has \(\binom{29}{9}=10,015,005\) possibilities before Lorentz contractions and constraints; this is an illustration, not a basis count. A dense \(10^4\)-square matrix over 32-bit residues already stores 400 MB; \(10^5\)-square stores 40 GB before elimination overhead. Full brute-force cohomology is not the cheap route. An extremal sparse filtration is essential, and no honest final dimension/runtime is available before constructing it.

Use modular linear algebra only for discovery and size estimates. Prove final zero/rank/completeness statements by exact rational certificates, or a rigorous multi-prime/height-bound argument. A single modular zero is not a characteristic-zero zero; a modular nonzero is a valid nonvanishing witness only once the rational expression and denominators have been justified.

### 4. Conditional shortcut: five minimal-twist graph shapes

This is the most promising smaller calculation found in this survey. It is a derived feasibility observation, **not a published answer to the physical question**.

In the interacting minimal-twist BV model, use the full quadratic differential as the kinetic term and all interactions of valence at least three. The action has a BF-type part with an infinite expansion in one field and an additional cubic interaction \(J=\frac16\int\gamma\partial\gamma\partial\gamma\). The BF-type part alone is one-loop exact; the extra interaction allows higher loops. See [Raghavendran-Saberi-Williams, 2111.03049](https://arxiv.org/abs/2111.03049). Propagator species and grading still matter; the graph argument below deliberately does not assert that every allowed shape has a nonzero tensor weight.

For \(\mathbb R^{d'}\times\mathbb C^d\), the local primitive anomaly graphs in [Wang-Williams, Prop. 3.21 and App. A.10](https://arxiv.org/abs/2407.08667v3) obey a Laman-type necessary condition. Put \(k=d+d'=6\) for the minimal twist. Self-loops vanish in the cited heat-kernel prescription (section 3.2); this property must be retained in the selected model and comparison. For a contributing connected graph without self-loops,

\[
 6V=5E+7,\qquad E-V+1=L,
\]

and every vertex subgraph of size at least two must obey

\[
 6V'\ge5E'+7.
\]

At two loops this forces \(V=12,E=13\). If all vertices have valence at least three, the number of uncontracted slots obeys

\[
 n=\sum_v\operatorname{valence}(v)-2E\ge36-26=10.
\]

At exactly ten slots all vertices must be cubic. This eliminates the infinitely many higher-valence interactions from this particular primitive sector, assuming the kinetic/interaction split just specified.

The sparsity inequalities exclude an internal leaf: deleting it would violate the inequality on the remaining eleven vertices. Thus internal degrees are two or three, and \(2E-2V=2\) leaves exactly two degree-three junctions. The connected possibilities are a theta graph or two cycles connected by a path. Each cycle must have at least seven edges, since \(6r\ge5r+7\); two disjoint cycles already exceed thirteen edges. Only theta graphs remain. Their three path lengths \(a\le b\le c\) satisfy

\[
 a+b+c=13,\qquad a+b\ge7,\quad a+c\ge7,\quad b+c\ge7.
\]

The five possibilities are

\[
 \boxed{(1,6,6),\ (2,5,6),\ (3,4,6),\ (3,5,5),\ (4,4,5).}
\]

The accompanying exact script enumerates these triples, constructs each graph, and checks the inequality on **all 4,083 vertex subsets of size at least two per graph**. This verifies the finite combinatorial step. It does not compute a Feynman weight, a BV sign, an anomaly period, or a physical Ward insertion.

**Critical comparison conditions:** ten uncontracted twisted BV slots have not been proved to equal ten physical external particles in the audited sector. In particular, the supersymmetry ghost/background used in twisting, the residual symmetry insertion and any homotopy transfer can change that correspondence. The minimal model uses a reduced grading; recovering physical ghost number one and weight eighteen must be demonstrated. A nonlinear transfer may dress lower twisted arities. Moreover a twist can annihilate the physical class. Before interpreting a twisted zero as a physical zero, prove that the image of \([\mathcal O]\) is nonzero and that the chosen twisted observable detects the relevant physical component. Before interpreting a nonzero twisted result as the desired physical coefficient, prove the normalized quantum comparison and counterterm equivalence. The interacting identification results in Q2 are valuable inputs, not a replacement for these checks.

**The actual pilot:** derive cubic vertex tensors and propagator species from the chosen model; list all allowed species decorations of the five shapes; evaluate Koszul signs and automorphism factors; use external representatives corresponding to the proposed detector; determine whether tensor algebra forces any or all weights to vanish. A symmetry/degree proof that all weights vanish would be cheaper than integration, but must be an identity in the correctly compared complex. If weights survive, compute the heat-kernel boundary integrals that represent the local anomaly, with their normalization, and combine the resulting cocycle before projection. Finite-renormalization terms and the transfer must remain consistent with the one-loop quantization.

Five unlabelled shapes do not mean five scalar integrals suffice. A deliberately crude external-labelling bound alone is \(5\times10!=18,144,000\), before division by automorphisms or use of polarization symmetries, and without species decorations. Conversely charge/type selection may eliminate most decorations. The exact number is an output of the tensor pilot. The integrals may involve exact periods; rational arithmetic alone is not a guarantee that their values are rational. Use symbolic exact constants or analytic identities, never a numerical near-zero as a proof.

**Conditional costs:** 2-4 expert weeks for the comparison-specific tensor pilot after Gate A, including the physical/twisted representative checks; a further 1-3 expert months for surviving reduced analytic weights if they admit manageable boundary-integral reduction. These ranges assume success of the comparison and small species algebra; either can fail. Graph enumeration itself is negligible and the finite checks took seconds. A workstation is adequate for enumeration; 32-128 GB is a provisional allowance for reduced symbolic algebra, not a demonstrated requirement. There is no defensible CPU-hour estimate for the unevaluated anomaly integrals. Obtain operation counts, memory peaks and one representative weight before committing larger resources.

### 5. Robust fallback: compute the local breaking, not the full amplitude

Use a specified component BV gauge fixing and a regulator for which a quantum action principle is established. Start from the **regulated Slavnov variation insertion**, including its evanescent pieces. Evaluate the local two-loop breaking at weight eighteen, with ghosts/antifields, all required lower-order counterterm insertions and the contribution corresponding to \((\Gamma_1,\Gamma_1)/2\). An absolute insertion calculation is required; a difference between two schemes is insufficient.

Keep generic external momenta, or use an explicitly controlled IR rearrangement. Taylor-expand only the UV-local part to the required order, including subtraction forests, then reduce to two-loop vacuum-type integrals with symbolic exponents/tensor numerators. A common mass can simplify this reduction but creates artificial IR/mass terms: it needs a valid subtraction prescription such as an appropriate R-star treatment or an independent off-shell check. Only after extracting the local breaking should one form the connected insertion and apply \(\mathfrak R\) and \(\Lambda\). Do not impose vanishing Mandelstams on the original loop integrals.

The potential saving is that the requested breaking coefficient can be far smaller than the full nonlocal two-loop ten-point amplitude. The complication is that the insertion includes a gravitino, gauge/ghost and open-algebra sector, not just a graviton integrand. An ordinary cubic two-loop ten-leg graph also has twelve vertices and thirteen internal edges, but the five-shape topological-holomorphic restriction does **not** apply to ordinary CJS diagrams.

A serious pilot should generate the insertion/vertex list and one representative family, establish the required evanescent order and compute the local UV reduction. Allow **3-12 expert months** for a component implementation and calculation if it remains tractable; this is an informed planning range, not a measured estimate. It could exceed that range if the projected basis fails to close or the regulator needs additional development. No honest diagram count or cluster allocation is available without the pilot. Avoid assigning a fictitious precision to the cost of an unconstructed ten-point ghost-number-one integrand.

### 6. Why the other tempting shortcuts do not decide it

| Proposed shortcut | What it can establish | What remains missing |
|---|---|---|
| Ward variation of ordinary cuts at isotropic kinematics | Checks of supersymmetric cut data at generic kinematics before specialization | Rational/evanescent/local contributions and a valid local-insertion comparison; isotropic loop specialization itself is unsafe |
| Difference of two acceptable regulators | Local scheme dependence and possible counterterm shifts | The absolute anomaly class: if \(\Gamma'_2-\Gamma_2=B\), the corresponding change of breaking is \(s_0B\) after lower matching, so the class cancels from the comparison |
| Reuse of the 430 classical columns | A known annihilated space and a strong calibration | Anomalous lower-point daughters and the full quantum equivalence category |
| Four-point two-loop UV coefficient | A ghost-zero divergence at the right derivative order | The ghost-one coefficient and nonlinear completion |
| Anomaly-free maximal twist | Zero in its twisted image | Proof that the physical obstruction survives and is detected there |
| Nonzero minimal-twist graph | A candidate twisted obstruction after all tensor/integral checks | Identification with the physical class, ghost number, detector, sign and absolute normalization |

### 7. Acceptance tests and decision gates

Before reporting a physical number, require the following independent checks: the existing classical source has the known nonzero pairing; the known removable upper space pairs to zero; explicit exact counterterm variations pair to zero after the same connected dressing; the answer is independent of gauge-fixing changes up to exact terms; lower identities used in factorization are restored; and the generic-to-isotropic order of operations is controlled. Modular exploratory results must be converted to exact certificates. An analytic vanishing mechanism should include the full sum over species and signs rather than a numerical sample.

The public classical separator has an exact characteristic-zero nonvanishing certificate, so it need not be recomputed from scratch to begin this project. A targeted replay/calibration is enough for this feasibility gate; a human review of the classical theorem remains a separate scientific priority.

**Recommended decision tree:** first prove the pairing and normalization comparison. Also determine whether the minimal twist detects this class. If both succeed, run the five-shape tensor pilot. If the twist comparison fails but the physical pairing is sound, price the regulated component-insertion pilot. If the pairing itself cannot be justified, stop with that precise missing lemma rather than treating a speculative projected calculation as decisive. A certified physical zero rules out cancellation; a nonzero result triggers the Q5 coefficient test and a full-class check.

## Q5. Absolute coefficient and the consistency check

**Verdict: ESTABLISHED M-theory target in specified amplitude and characteristic-class conventions; OPEN conversion from that target to the public certificate's chosen source parameter.**

### 1. An unambiguous four-particle convention

Let \(f=\mathcal A_4/\mathcal A_{4,\mathrm{tree}}\), with the same kinematic/tree normalization in numerator and denominator. In the convention used by [Chester-Pufu-Yin, 1804.00949v3, eqs. (1.1)-(1.3), footnote 9](https://arxiv.org/abs/1804.00949v3), the protected local terms are

\[
 f(s,t,u)=1+\frac{\ell_{11}^6}{384}\,stu
          +\frac{\ell_{11}^{12}}{491520}\,(stu)^2
          +\text{loop/nonanalytic and other higher-order terms},
 \qquad s+t+u=0,
\]

where

\[
 2\kappa_{11}^{,2}=(2\pi)^5\ell_{11}^{,9}.
\]

These are coefficients in an amplitude ratio, **not** coefficients multiplying an unspecified tensor denoted simply \(R^4\) in a Lagrangian. The second displayed local term is the protected \(D^6R^4\) term. The exact relation is

\[
 \frac{1/491520}{(1/384)^2}=\frac3{10}.
\]

It matches the project's order-two relation after the same amplitude normalization is imposed.

In the common membrane/flux Planck-length convention

\[
 2\kappa_{11}^{,2}=(2\pi)^8\ell_p^9,
 \qquad \ell_{11}=(2\pi)^{1/3}\ell_p,
\]

the **same** amplitude terms read

\[
 f=1+\frac{\pi^2}{96}\ell_p^6\,stu
       +\frac{\pi^4}{30720}\ell_p^{12}(stu)^2+\cdots.
\]

The ratio remains \(3/10\). The two presentations are identical, not different predictions. With hbar restored in the quantum-length definition, \(\ell_p^9=2\hbar\kappa_{11}^2/(2\pi)^8\); the displayed source coefficients are conventionally quoted at \(\hbar=1\).

If the deformation parameter is chosen to be precisely the coefficient of \(stu\) in this amplitude ratio, its cube is

\[
 \left(\frac{\ell_{11}^6}{384}\right)^3
     =\frac{\ell_{11}^{18}}{56,623,104}
     =\frac{\pi^6\ell_p^{18}}{884,736}.
\]

This is the numerical target multiplying an obstruction defined with a unit amplitude-normalized first-order vertex. It is not automatically the cube of the parameter called beta in a different action or in the audit's raw-trace source.

### 2. The characteristic coupling in membrane conventions

A useful fully specified action convention is given by [Haupt-Lukas-Stelle, 0810.2685, eqs. (2.9)-(2.15)](https://arxiv.org/abs/0810.2685). In their notation,

\[
 \beta_{\mathrm{HLS}}=(2\pi)^{-2}
       \left(\frac{\kappa_{11}^2}{2\pi^2}\right)^{2/3}
       =(2\pi)^2\ell_p^6,
 \qquad
 X_8=\frac{p_1^2/4-p_2}{48}=-I_8,
 \quad I_8=\frac{p_2-p_1^2/4}{48}.
\]

The characteristic term is

\[
 S_{\mathrm{GS}}=-\frac{(2\pi)^4\beta_{\mathrm{HLS}}}{2\kappa_{11}^2}
                  \int C_3\wedge X_8
             =+T_{\mathrm{M2}}\int C_3\wedge I_8,
 \qquad T_{\mathrm{M2}}=\frac1{(2\pi)^2\ell_p^3}.
\]

Equivalently its coefficient inside an overall \(1/(2\kappa_{11}^2)\) is \(+(2\pi)^6\ell_p^6\) when written with \(I_8\). This fixes a convention for the physical characteristic coupling and its sign relative to their classical action, which contains \(-C_3\wedge G_4\wedge G_4/6\) inside that prefactor. Reversing an orientation or redefining the magnetic/C-field sign changes how it should be written elsewhere; compare full actions, not isolated signs.

For the vector trace convention

\[
 X_8^{\mathrm{raw}}=\operatorname{tr}R^4
                -\tfrac14(\operatorname{tr}R^2)^2,
\]

the normalized characteristic class is

\[
 X_8=\frac{X_8^{\mathrm{raw}}}{192(2\pi)^4},
 \qquad I_8=-\frac{X_8^{\mathrm{raw}}}{192(2\pi)^4}.
\]

Thus an unlabelled coefficient of \(C\wedge X_8^{\mathrm{raw}}\) is not the coefficient of \(C\wedge I_8\), nor the coefficient \(\ell_{11}^6/384\) of the four-point amplitude. These are related by the supersymmetric completion and the kinetic conventions; one must state those relations when calibrating the loop comparison.

### 3. What the present audit does and does not fix

The public papers establish a nonzero quintic source normalization and the relative order-two factor. They do not evaluate the full absolute conversion from their raw characteristic/quintic parameter to the above physical four-point convention. The classical nonvanishing proof did not need it. The two-loop cancellation test does.

The value \(950\pmod{1009}\) is a certificate fingerprint in a fixed rational/integer evaluation convention. It is not a real number 950 in Planck units, a physical sign, or an anomaly coefficient. The public packet also supplies a nonzero exact signed contraction; its normalization and the field/polarization conventions must be transported before comparison. The earlier conditional separator with residue 945 is a different certificate and must not be substituted for the universal one.

Define a unit-amplitude first-order deformation, rebuild or rescale its lower source in the same conventions as the loop insertion, and then compare the actual signed characteristic-zero numbers. If that source is \(P_{\rm amp}\), the necessary test in common Planck units is

\[
 \Lambda\mathfrak R(\mathcal A_{2,\mathrm{phys}})
   =-\frac{\pi^6\ell_p^{18}}{884,736}\,
      \Lambda(P_{\rm amp}),
\]

where common coupling/external-state factors must be stripped on both sides in the same way. An alternative is to normalize the source by a unit \(C\wedge I_8\) coefficient and use the action convention above. Both routes must agree after conversion. A successful single-pairing comparison still requires the full-class sufficiency check of Q4.

## Stage-1 decision and recommended next work

| Item | Verdict | What has been settled | What is still missing |
|---|---|---|---|
| Q1 | **Established / open comparison** | Fractional-hbar and weight counting; counterterm sectors; local BV cancellation equation | Proof that the quantum local insertion descends to the audited residue quotient |
| Q2 | **Established scope / open answer** | Published four-point divergences, matching coefficients, anomaly and twist theorems have been distinguished | No located published theorem or computation decides this physical two-loop class |
| Q3 | **Argued / open** | Strong reasons for expecting restoration, and explicit loopholes in the usual shortcuts | A regulator/restoration theorem or an absolute anomaly calculation |
| Q4 | **Argued conditional feasibility** | A gated program; exact five-shape inventory in the specified twisted sector; fallback and cost ranges | Physical/twisted comparison, tensor weights, analytic anomaly integrals and class detection |
| Q5 | **Established target / open calibration** | \(\ell_{11}^6/384=\pi^2\ell_p^6/96\) in the amplitude ratio; characteristic coupling and \(3/10\) check | Absolute transport to the project's source and loop-insertion conventions |

**Recommendation: proceed to the bounded Gate A comparison, not directly to the complete two-loop ten-point amplitude.** The question remains open. The low-cost opportunity is to prove that the desired quantum class can be measured by the existing functional and, if possible, by the much smaller minimal-twist calculation. Failure of that comparison is a meaningful outcome that should precede a large calculation. There is currently no justified verdict that pure 11D supergravity either has or lacks the required anomaly, and no justified assertion that M-theory cancellation has been demonstrated.

## Evidence and reproducibility record

The public release was treated as a conditional scientific input, with its stated independent-AI audit status, not as a human-reviewed theorem. Background consulted includes the overview's Theorem 2.6 and section 4; the order-two and order-three papers; their component, symbol and sewing sources; `CLAIMS.yaml`, `README-for-agents.md`, the replay instructions and the relevant order-three audit/provenance notes. The review focuses on the universal order-three source, not only the earlier conditional case.

For a targeted follow-up, the exact signed source contraction is available inside public `2-evidence/order-three-code/certificates.zip`, member `certificates/order3-diagnostics/D2-audit.zip`, nested file `d2-source-only-dual.json`. Its `value` field is a negative integer with 1,328 magnitude digits; the decimal-string SHA-256 recorded during inspection is `c406634df10698e96a124fabbbd43597836eec2ec05fb922325782b814a839b1`. That record identifies the inspected value; the normative definitions and verification code are in the public packet. Only individual archive members were read in memory; the large archives were not extracted wholesale. The physical D9 packet and the D5 positive control are useful calibration inputs; an outstanding broader positive-control task in the public log should not be described as completed here.

The primary literature links are embedded next to the claims. Versions matter: the 2026 Wang-Williams v3 result and the corrected Aggarwal et al. v3 four-point comparison were used; older versions should not be substituted without checking their changed scope. The absence of a located deciding result is limited to the survey described in Q2.

Companion files in this folder:

- `EXACT-CHECKS.py`: dependency-free exact integer/rational checks of the counting, coefficient ratio/cube, five theta shapes, all their vertex-subgraph inequalities, and illustrative size estimates. Run with Python 3.11 or later.
- `EXACT-CHECKS.json`: its reproducible output, explicitly marked as not computing an anomaly coefficient or transfer map.
- `handoffs/Q1-formulation.md` through `handoffs/Q5-normalization.md`: per-item handoffs ending in strategy reflections. The final handoff records completion and the consolidated recommendation.

All numerical checks performed for this stage used exact integers or fractions; no floating-point vanishing claim was used. No helper agents were used. Reviews were checked during the work and no DECISION files were present at those checks. All persistent writes were confined to this designated two-loop folder. No scratch files were retained elsewhere, and the public `I8/` folder was not modified.
