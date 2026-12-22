# Gate A: the ten-point detector and physical normalization

**Verdict (17 November 2026): OPEN; Gate A has not passed. The audited separator is not yet established as a detector of general two-loop supersymmetry anomaly classes, and its absolute amplitude normalization is not fixed.** The precise obstruction is the unproved passage from the full ghost-one connected insertion, with its coupled lower Ward defects, to the positive Ward-closed nine-leg domain on which the 430-column certificate applies. The classical core, physical transfer, and Ward-kernel replays pass. An unrestricted numerical enlargement contains the source exactly, but no admissible local BV counterterm realizing that enlargement has been constructed; this is **not** a proof that a physical detector is impossible. No error in the classical theorem was found. The known physical coefficient is reproduced below, with the remaining conversion factor isolated. Do not start loop integrals or the twisted graph calculation on this evidence.

| Task | Verdict | Result and unresolved part |
|---|---|---|
| G1 | **Established formal comparison / open quantum implementation** | The renormalized 11D local BV cochain category can be matched to Theorem I. The regulator, evanescent reduction and lower-order restoration remain assumptions for an actual loop calculation. |
| G2 | **Open** | The connected insertion into the effective BV complex is defined. Exact-counterterm descent to the audited residue quotient is proved only under an additional lower-Ward restoration hypothesis. No general descent or physical counterexample is obtained. |
| G3 | **Established with finite checks for the classical map / open insertion calibration** | All 430 exact zeros, the signed source, generic channel census and physical row comparisons replay. The identification with the insertion of (S1,S2) needs the missing G2 comparison. |
| G4 | **Open** | The physical coefficient cube is fixed. Lambda(P_amp)=mu Lambda(P_unit), with mu=xi(sigma t0)^3/g0 still unevaluated. No absolute rational answer is claimed. |
| G5 | **Not undertaken** | Its prerequisite G1-G4 success is absent. A scalar image being at most one-dimensional does not prove that the anomaly quotient is one-dimensional. |

This records G1-G4 verdicts under the requested completion criterion; it does not claim the nominal four-to-six-hour elapsed-time limit was exhausted. The scientific question remains unresolved. The detailed connected-insertion attempt is retained in `G2-WORKING.md`. Per-task handoffs are in `handoffs/`. No helper agents or loop integrals were used.

## G1. Category and its relation to the classical theorem

Work over a characteristic-zero field, complexifying the physical real theory for tensor calculations, near the flat vacuum on a contractible invertible-frame chart. Let C^g_18 denote translation-invariant local densities of ghost number g and relative weight 18, with finite jet order at each field arity, modulo horizontal divergences. The underlying variables are the CJS coframe, three-form and gravitino; diffeomorphism and Lorentz ghosts; the commuting supersymmetry ghost; the three-form two-form ghost, one-form ghost-for-ghost and scalar next-stage ghost; and all their antifields. Use the full interacting differential s0=(S0,-), including the open-algebra terms. The explicit component master action supplies these structures; it is not a quantum restoration theorem. [Michishita, sections 2-4](https://arxiv.org/html/1606.08171v2).

A candidate anomaly satisfies

\[
 s_0 A+dA^{(2,10)}=0,\qquad
 A\sim A+s_0B+dC,\quad B\in C^0_{18}.
\]

The body counterterm degree is twenty. Ghost and antifield components have the corresponding engineering weights; they are not all twenty-derivative bosonic monomials. Keep the free multiplet, kinetic residues and asymptotic supersymmetry representation fixed. Remove redundant quadratic terms perturbatively and transport external states when changing variables; do not resum them into extra poles.

The crucial point is that **B is an arbitrary allowed local counterterm, not necessarily a supersymmetric functional**. Its variation is precisely what can repair a breaking. The cohomological distinction between removable breakings and symmetry-preserving remaining counterterms is also explicit in the general BV framework. [Barnich-Brandt-Henneaux, section 2.6](https://arxiv.org/html/hep-th/0002245v3).

Theorem I uses this local functional framework, with covariance and the fixed physical data, and asks whether S3 can solve s0 S3=-(S1,S2). Its use of Ward-closed complete trees is a consequence of assuming a solution. It does not identify all C^0_18 cochains with the 430-dimensional space J. See the [paper, standing assumptions and Theorem I](../../../1-papers/src/order-three/main.tex), and [O1](../../../2-evidence/provenance/collab/order3-paper/O1-axioms.md).

The equivalences require the following care.

* **Covariance.** Poincare covariance of final representatives differs from local gauge invariance of intermediate counterterms. Gauge potentials and gauge-noncovariant primitives must remain in the BV complex. For a translation-invariant Lorentz-invariant breaking exact in the same tensor/jet algebra, an invariant primitive can be selected: at each finite homogeneous piece project onto the trivial representation of the complexified Lorentz group. Complete reducibility makes this projection natural, so it commutes with the equivariant s0 and d. Apply it coefficientwise in the formal field expansion. This argument does not cover explicit-coordinate counterterms, extra fixed Lorentz tensors, a nonlocal primitive, or a changed field complex.
* **Canonical transformations.** A generator F has ghost number -1; (S0,F) has ghost number zero. By contrast B has ghost number zero and (S0,B) has ghost number one. These are different equivalences. Lower vertices, sources and external bases must be transported together under a canonical change.
* **Equations of motion.** Use the antifield/Koszul-Tate resolution and its identities. Simply deleting Euler-proportional expressions before computing the cocycle equation can lose the open-algebra completion.
* **Gauge fixing.** Retain the full reducibility tower before eliminating contractible pairs. A proper nonminimal gauge-fixing sector changes representatives, not the local anomaly cohomology, within the usual BV contraction hypotheses.
* **Evanescents.** The physical 11D complex is the target of renormalization, not a prescription to erase evanescent terms before subtraction. A regulator-dependent term proportional to epsilon can multiply a pole and leave a finite contribution. First retain those contributions, restore and match lower identities, and extract the finite local breaking. Comparison of two prescriptions by s0 B is conditional on those common lower data. No such complete two-loop prescription is constructed here.

Thus G1 fixes a coherent formal category and the scope of its classical comparison. It does not establish that a particular regulator realizes it without additional work.

## G2. The insertion map, the restricted result, and the missing lemma

### Connected insertion before taking the special residue

Fix a proper gauge-fixed free contraction at generic momenta. Define T(A) by summing connected trees with exactly one marked local BV vertex from A and all other vertices from S0, with the standard graded symmetry factors and propagators. Retain source/antifield legs during this operation. This includes lower-arity components of A and every classical attachment; it is not just the ten-field contact part of A.

Equivalently T is the linearization of classical BV elimination at S0. Moving the free differential along a marked edge collapses its propagator; the collapsed terms cancel the corresponding vertex terms of the master equation. Including the open-algebra vertices gives

\[
 T(s_0B)=d_{\rm eff}T(B),\qquad
 d_{\rm eff}=(S_{0,\rm eff},-),\qquad
 d_{\rm eff}T(A)=0\quad\text{if }s_0A=0\pmod d.
 \tag{1}
\]

These are identities in the **full effective BV complex**. They do not assert that a numerical component of T(s0B) vanishes. The tree differential/edge argument is the same mechanism described in the project's [order-two W1 comparison](../../../2-evidence/provenance/collab/order2/ORDER2-PROOF.md), now linearized with a marked insertion.

Obtain the connected Ward insertion by differentiating in the symmetry source, amputating physical external legs at generic conserved momenta, and then taking the constant supersymmetry-ghost component. The supersymmetry ghost is not an additional physical asymptotic particle. For local gauge identities retain its momentum until the identity is formed. Three-form gauge/reducibility and antifield components participate before this extraction; setting them to zero at the start is unjustified.

Nonlinear external characteristics have no one-particle pole at a generic root: their inputs split into at least two proper subtrees. LSZ removes them under the fixed free normalization. Linear endpoint corrections must be retained or transported with the external basis. Gauge-exact endpoints cancel only using the full marked identity, including its anomalous terms. Equation (1) therefore retains the lower identities rather than declaring them homogeneous.

At the first breaking of order hbar squared, the insertion is dressed by classical S0 trees. The local insertion itself must already incorporate the renormalized Slavnov expression s0 Gamma2+(Gamma1,Gamma1)/2 and the relevant counterterm contributions. This report computes none of those loop terms.

### Candidate residue and why the classical proof does not yet apply

Use the same regular spin frames and two-parameter shell as the classical calculation,

\[
 p_i=h_i+t a_i+s b_i,\quad
 p_I^2=A_I t+B_I s,\quad Q_\eta=tC_a+sC_b.
\]

For generic h,a,b keep all 501 roots separate. A candidate insertion read takes the t^0 s^0 coefficient of the eta component of T(A), after generic LSZ, divides out the common ordered negative-charge volume and the calibrated common scalar, and then specializes its polynomial tensor to the 262 evaluations. If these operations are defined, call their composite R.

For a counterterm tree W_B, the corresponding Ward part at t=0 is

\[
 [s^0]\,Q_\eta W_B(0,s)=C_b[s^{-1}]W_B(0,s),
 \tag{2}
\]

with the source/endpoint terms controlled as above. A pure local ten-particle contact has no s^-1 coefficient. Lower counterterm vertices with propagator attachments do. Thus locality alone does not prove Lambda R(s0B)=0.

There are three separate unproved implications:

1. The selected ghost-one coefficient must admit the same six-charge factorization and a polynomial, choice-independent strip.
2. The lower anomalous identities must permit the same daughter ceilings and pole cancellation. The 984 and 765 exclusions in the classical channel census use homogeneous Ward identities.
3. The soft gauge test must eliminate the same low jets, and the resulting parent must satisfy all ten residual Ward equations. Only then does H6 place it in J.

Wess-Zumino consistency does not immediately supply these statements. Already in a restored rigid supertranslation sector, the two odd-parameter components obey an equation of the form Q_N A_eta+Q_eta A_N=0. On the slice Q_eta=s C_b, its constant coefficient includes C_b A_N,-1 and, if Q_N varies in the transported frame, Q_N,1 A_eta,-1. It does not imply Q_N,0 A_eta,0=0. Local gauge and antifield terms supply further coupled terms in the complete equation. The omitted negative Laurent coefficients are exactly where lower insertion attachments can enter.

The published [D9, section 1](../../../2-evidence/provenance/collab/certificates/order3-diagnostics/ordinary-transfer/D9.md) explicitly distinguishes its necessary condition for a completed solution from the dressed curvature of arbitrary partial vertices. G2 asks for the latter comparison.

### A restricted proposition that does follow

Assume B is an infinitesimal weight-18 deformation of S0, with fixed free data, whose complete physical trees satisfy every required gauge and supersymmetry identity through nine particles. Also retain the ordinary locality, factorization and frame hypotheses used in the classical theorem. Then its ten-particle Ward residue is annihilated by Lambda.

Indeed every daughter in a ten-particle cut has at most nine legs, so the homogeneous Ward bounds apply. Degree twenty and the daughter ceilings leave only a classical cubic joined to the order-18 nine-leg tree. The strip of that tree is positive, conserved and joint by the same polynomial/soft argument, hence belongs to J. The residue is a common multiple of D T_B, and Lambda D J=0. This proves exact-counterterm independence **after lower Ward restoration**.

To promote this to the requested cohomology pairing, one must prove that the relevant classes have local representatives with that restoration, that the choices change the scalar only by the controlled boundaries, and that the classical obstruction can be put in that form. Rational division by a kinetic operator is not a local restoration. Neither the finite H6 matrix nor the classical existence-by-contradiction argument supplies these missing local primitives.

### Enlargement diagnostics, without a false counterexample

Let G be the 262-by-787 unrestricted scalar-trace matrix. Exact rational multiplication gives

\[
 Gx=P,\qquad x=\texttt{local-data.json.gz:particular}.
 \tag{3}
\]

All 262 equalities are checked by the supplied replay. If the whole unrestricted numerical image were the removable space, no linear separator could detect P. In particular

\[
 \Lambda G(e_{31}-e_{32}+e_{33})\equiv654\pmod{1009},
\]

and Lambda G has 779 nonzero coordinates. The separately replayed H6 ablation realizes that trace in a positive conserved SL5 tensor with full graded permutation covariance, but its Ward variation is -51,960,996,044,840, or 580 modulo 1009.

These facts do **not** establish a physical exact-breaking witness. Neither x nor the ablation tensor has been lifted to an ordinary Lorentz-covariant B with its full ghost/source/LSZ insertion evaluated. Moreover the scalar D formula uses jointness to move charged actions to neutral legs; its use on an arbitrary nonjoint lift can omit terms. Inferring a physical failure from 654 alone would repeat the comparison gap.

A small exact linear-algebra model clarifies the logical distinction. Let d(b)=p+w, O=p and the proposed read be a(p)=1,a(w)=0. O is nonexact, but a(d(b))=1, so this read is not a cohomology functional. The corrected read a'(p)=1,a'(w)=-1 does descend and still detects O. The replay checks these identities. This model is not 11D supergravity; it shows why classical nontriviality neither validates the chosen read nor rules out a correction using omitted components.

**G2 verdict:** open. The needed certificate is either a full local lower-restoration/transfer proof, an explicitly evaluated admissible exact-breaking counterexample, or a complete enlarged ghost-one boundary matrix with a surviving dual. None is supplied by the classical packets alone or constructed in this attempt.

## G3. What was replayed and what it calibrates

The public release was never modified. `core`, `physical` and `kernel` passed with assertions enabled. Python 3.12.14 was used; `python-flint==0.9.0` was installed only in disposable scratch for the dependency-requiring modes.

| Check | Observed result |
|---|---|
| Universal separator | 419 relative columns and 11 lifts annihilated exactly |
| Signed source | Negative integer, 1,328 magnitude digits; residue 950 modulo 1009 |
| Source decimal SHA-256 | `c406634df10698e96a124fabbbd43597836eec2ec05fb922325782b814a839b1` |
| D5 lower control | 360 individual spin cancellations; 1,299 homogeneous equations and the 1,179 minor checked |
| D8 gauge/frame control | 102 charts; 17,136 mass evaluations; 720 Clifford comparisons |
| Two-parameter channels | 501 distinct roots; 2,004 assignments; 45 cubic-nine and 210 quintic-seven survivors |
| Mixed source | All 262 physical rows; 176,080 daughter frames; 153,368 weighted evaluations |
| Cubic attachments | All 206,194 entries; reference contributions 991 and 18 modulo 1009 cancel exactly |
| H6 kernel | Bound and attainment 430; marked affine defect bound 1383 |
| H6 minors | Pure parent/plane minor 403; a different eleven-block minor printed by saturation is 114 |
| Ward ablation | Twelve parent checks; exact nonzero variation -51,960,996,044,840 |

The two displayed H6 minor values belong to different matrices. `saturation.py` verifies both; their difference is not an error. All arithmetic assertions used for vanishing are rational/integer. Modular nonzero minors are only used in their valid role as characteristic-zero lower-rank witnesses.

`EXACT-RECEIPT.json` stores the complete signed source integer, the complete three-graph integer, archive-member digests and the exact coefficient checks. `REPLAY-GATE-A.py` independently compares the reconstructed source with every physical row, multiplies the covectors against the upper data, and rechecks the two transverse directions before specialization. It never evaluates a singular ten-point amplitude at the isotropic point.

These certify the classical P and its annihilated upper image. They do not prove

\[
 \Lambda R((S_1,S_2))=\Lambda(P).
 \tag{4}
\]

For (4), one must additionally apply the marked BV transfer to the actual obstruction, including any local corrections needed through nine particles, and identify its ghost component and normalization with the classical Ward residue. The restricted G2 proposition explains why such a locally restored representative would give the expected result. Its existence and normalized transfer are not checked by replaying P.

## G4. Physical coefficient, residual scale, and signs

Put Q=stu. The project's four-wave convention is

\[
 A_4^{(0)}=t_0K_4/Q,\quad
 A_4^{(1)}=\lambda K_4,\quad
 A_4^{(2)}=cQK_4,\quad 10ct_0=3\lambda^2.
\]

Thus the coefficient of Q in the amplitude ratio is alpha=beta lambda/t0. The [public D3 normalization ledger](../../../2-evidence/provenance/collab/certificates/order3-diagnostics/D3.md) gives

\[
 k=\sigma\lambda,\quad
 T_2=\frac{k^2}{g_0}U_2,\quad
 \beta^3P_{\rm phys}=\frac{\xi\beta^3\sigma^3\lambda^3}{g_0}P_{\rm unit}.
\]

Consequently, with A=Lambda(P_unit) equal to the signed integer in the receipt,

\[
 \boxed{\Lambda(P_{\rm amp})=\mu A,\qquad
 \mu=\frac{\xi(\sigma t_0)^3}{g_0}.}
 \tag{5}
\]

This isolates the exact missing number. The 3/10 ratio and the unit packet k=g0=xi=1 do not determine mu.

In the amplitude convention of [Chester-Pufu-Yin, equations (1.1)-(1.3) and footnote 9](https://arxiv.org/html/1804.00949v3), alpha_M=ell11^6/384=pi^2 ellP^6/96. Keeping pi symbolic, exact arithmetic gives

\[
 \alpha_M^3=
 \frac{\ell_{11}^{18}}{56,623,104}
 =\frac{\pi^6\ell_P^{18}}{884,736}.
\]

Restoring hbar by ellP^9=2 hbar kappa11^2/(2pi)^8 gives the equivalent expression

\[
 \alpha_M^3=
 \frac{\hbar^2\kappa_{11}^{4}}{14,495,514,624\,\pi^{10}}.
 \tag{6}
\]

If the detector and its sign transport were established, the necessary equation would therefore be

\[
 \boxed{q_{2,\rm phys}=
 -\frac{\pi^6\ell_P^{18}}{884,736}\,\mu A.}
 \tag{7}
\]

After stripping the common hbar^2 kappa11^4 and identical external-state factors, its right side is -mu A/(14,495,514,624 pi^10). Equation (7) is **not yet an equation between two known-normalization numbers**: mu is unknown and q2 has not been defined on the full quotient.

There is an additional action-side check. In [Haupt-Lukas-Stelle, equations (2.2), (2.9)-(2.11)](https://arxiv.org/pdf/0810.2685), with classical -C G G/6 and the vector trace,

\[
 X_8=\frac{X_8^{\rm raw}}{192(2\pi)^4},\quad
 \beta_{\rm HLS}=(2\pi)^2\ell_P^6.
\]

After removing the overall 1/(2 kappa11^2), the coefficient of C X8_raw is

\[
 -\frac{\beta_{\rm HLS}}{192}
 =-\frac{\pi^2\ell_P^6}{48}=-2\alpha_M.
 \tag{8}
\]

This is an exact conversion in that action convention, not a value for k/alpha in the audited charge strip.

The remaining ledger is explicit:

* The raw characteristic read is +8 kappa_seed in stripped curvature units, or +kappa_seed/2 with the alternate metric-curvature normalization. To compare it with the unit reduced quintic one must evaluate the *same* functional on its restored six-charge tensor. D3 calls this D(Uhat1) and gives k=8 kappa_seed/D(Uhat1).
* The first-order reference four-graviton reads 32 and 2 differ by the four linear-curvature factors. They are reference-tensor values, not an evaluated physical lambda0. See the [first-order appendix](../../../1-papers/src/order-two/appendices/first-order.tex) and [dependency index S1/S1a](../../../2-evidence/provenance/collab/order2/DEPENDENCIES.md).
* The absolute cubic g0 and inverse-kinetic factor xi must use the same physical external normalization as t0. The opposite kinetic-block signs and the relative mixed/classical signs are replayed, but their common absolute conversion is not.
* The ordered six-charge volume, supersymmetry ghost, Fourier i convention, epsilon orientation, curvature sign and magnetic/C-field convention must all be transported together. The negative integer A fixes the sign only in the published numerical frame. Equation (8) alone does not transport that frame.

No exact rational value of mu or Lambda(P_amp) is established here. Setting mu=1 would be a normalization assumption, not the requested computation.

## G5. Detection range

Not attempted beyond the logical distinction. Once defined, a scalar functional has image of dimension at most one. This says nothing about the dimension of H^(1,11)_18 or its kernel. Matching one pairing would only be necessary for cancellation unless all other class components were controlled. The 262 measurements and the 430 ghost-zero Ward tensors do not classify ghost-one anomalies.

## Certificates and replay

Run from `gateA/` with Python 3.11 or later and assertions enabled:

```text
python -B REPLAY-GATE-A.py --output EXACT-RECEIPT.json
```

The default release path is the public `I8/2-evidence/order-three-code/`. Override it with `--release PATH` if relocated. The script reads individual nested archive members in memory. It writes a receipt only when requested, and only beneath its own Gate A directory. It verifies integers/Fractions, not a floating-point near-zero.

For the unchanged public driver, use an existing disposable scratch parent **outside** the release:

```text
python -B replay.py core --scratch SCRATCH_PARENT
python -B replay.py physical --scratch SCRATCH_PARENT
python -B replay.py kernel --scratch SCRATCH_PARENT
```

Run these from `I8/2-evidence/order-three-code/`. The driver checks release hashes, extracts only the named members, uses `-B` for child interpreters, and deletes its own extraction directory. `physical` and `kernel` require the dependencies listed in the public README; this run used python-flint 0.9.0. The Gate A wrapper also supports `--public-mode core|physical|kernel --scratch SCRATCH_PARENT` and captures that transcript in its output receipt. The saved `EXACT-RECEIPT.json` includes the successful core transcript. `REPLAY-RUNS.json` records the separately observed physical/kernel results and the dependency failures preceding the successful physical run.

For the Ward-ablation replay, stage only `audit-order3/h6_ward_ablation.py` and `certificates/order3-centered-separation/order3-centered-separation.zip` from `certificates.zip`, preserving those relative paths under disposable scratch, then run the former with `python -B`. The observed output is retained in `ABLATION-REPLAY.txt`. No whole large archive extraction is needed.

The existing public arithmetic is a conditional input about the stated classical category, not a human-reviewed theorem. This attempt found no classical error and no admissible exact-breaking counterexample. The next substantive work is the local ghost-one comparison in G2 and the common physical Clifford/kinetic calibration in G4; the current result does not authorize interpreting a projected loop number as an anomaly coefficient.
