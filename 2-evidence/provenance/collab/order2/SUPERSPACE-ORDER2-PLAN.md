# Superspace at second order · work estimate and proof obligations

**Target.** Work over \(D_3=\mathbb K[\beta]/(\beta^3)\) in the same local formal category about an invertible frame. Produce finite covariant constitutive functions for the eleven-dimensional superspace torsion and flux components, and prove that
\[
 dG_4=0,\qquad dG_7=\tfrac12G_4\wedge G_4+\beta I_8(R)
\]
together with those functions define the corrected component Euler system, including the fermionic equations. Equivalence is required functorially, modulo the same gauge and conventional choices, on arbitrary coefficient superalgebras over \(D_3\). The stationary and geometric quotients should be \(D_3\)-flat. The word *flat* here refers to the deformation module and the absence of new \(\beta\)-torsion. A geometry satisfying the system may have nonzero spacetime curvature.

**Starting point.** The [component proof](ORDER2-PROOF.md) gives a finite reduced natural stationary primitive at weight three and an ordinary component master solution. In the source-reference chart \(D(iY-hZ_A)=-Z_A\); the action top of the selected natural source is the prescribed variation of the first-order action, with its potential and connection transgressions. Strict natural Koszul–Tate lifting at fixed weight supplies a natural characteristic once the finite natural action lift and the membership of its local parameter defect in the generated Euler ideal are exhibited. This is more information than the four-wave coefficient alone. The numerical rigidity result leaves choices of individual cochains, connection, frame, currents and component representatives. Those choices enter the superspace maps.

### 1. Deliver the natural pair in one chart

Supply representatives of \(S_0,S_1,S_2\), all \(Q_0,Q_1,Q_2\) on the physical multiplet, and a natural current in the same chart. Track the complete ordinary transport back to the selected reference representative. Exhibit a representative of \(S_2\) depending on \(C\) only through \(F=dC\) and its jets, modulo an allowed current. The explicit potential terms are the classical \(CFF/6\) and the first-order \(C I_8\) in the fixed conventions. The check is the coefficient of every freely prolonged local parameter in
\[
                  Q_0 S_2+Q_1 S_1+Q_2 S_0=0\pmod{d_H}.
\]
A written existence proof can use a specified finite linear section in each stationary and strict KT solve. Distinguish it from the larger project of tabulating the complete dense sextic body. Record which operations preserve naturality, bounded derivative order and the potential-independent reference chart. The ordinary cocycle comparison in I7 only needs its forward map on the selected source. A normal-coordinate projection commuting solely with the strict KT differential cannot be used as a retraction of the full Noether complex.

### 2. Lift the stationary resolution and local symmetry algebra

Use the actual Euler generators, Noether identities, open gauge algebra and form reducibility. Construct the corrected strict KT differential with
\[
 \delta_0\delta_2+\delta_2\delta_0+\delta_1^2=0 .
\]
On gauge antifields this includes \(R_0^\dagger E_2+R_1^\dagger E_1+R_2^\dagger E_0=0\). On all positive-antighost cycles use three successive classical lifts, or two insertions of the positive-\(\beta\) perturbation in a classical contraction. Verify that the degree-zero transfer has zero differential and the stationary quotient \(A/I\) is flat. For a flat \(D_3\)-module \(M\), \(\operatorname{Ann}_M(\beta)=\beta^2M\) and \(\operatorname{Ann}_M(\beta^2)=\beta M\). Apply the three-layer argument to the gauge anchor. Keep \(Q_1^2\) in the order-two closure residual and construct the second-order parameter laws and trivial symmetries from the genuine identities. The finite natural tensor/ghost algebra must be closed under the resulting differential.

### 3. Produce the two generalized fluxes

In the invariant part of the action treat \(F\) and its jets by variational differentiation and set \(H_7=-\mathcal E_F(L_{\mathrm{inv}})\) with the first-order sign. Derive its body equation with the selected explicit \(C\)-terms. For \(\omega_\beta=\omega_0+\beta\omega_1+\beta^2\omega_2\),
\[
 \beta I_8(R_\beta)=\beta I_8(R_0)+\beta^2\,dT_7(\omega_1;\omega_0).
\]
In the trace convention \(I_8\propto\mathrm{tr}R^4-\tfrac14(\mathrm{tr}R^2)^2\), the same normalization multiplies \(4\mathrm{tr}(\omega_1 R_0^3)-\mathrm{tr}(\omega_1R_0)\mathrm{tr}(R_0^2)\). Add \(+\beta^2 T_7\) to the old current when passing from the old connection source to the new one. Construct the four- and seven-form descents, retaining \(\gamma_1 G_{\bullet,1}\), \(\gamma_2 G_{\bullet,0}\), \(G_{4,0}G_{4,2}\), and \(G_{4,1}^2/2\). Prove the successive residuals are closed and apply the established horizontal contraction in positive spectator degree **below** form degree eleven. Verify the body equations before making these lower-form applications.

### 4. Return to supercoframes and constitutive readouts

Use exact pairs \(U,V=\gamma U\) for the corrected local symmetry algebra, with their derivatives. Invert the triangular coordinate and body changes through \(\beta^2\), keeping the quadratic Fréchet term. Verify flatness on killing the pairs, including the odd coordinates. On the pair ideal invert the corrected pair-count operator \([\gamma,\sum U\partial_V]\) layer by layer. Prove the resulting projection is multiplicative and commutes with \(\gamma\). Restore the free coframes, retain the relative Lorentz correction, and construct the finite odd realization in normal gauge. Positive odd degree bounds the radial recursion by 32. It does not bound the number of undifferentiated ordinary frame perturbations.

Use the actual intrinsic tensors \(f=(G_4)_{4,0}\), \(r=(T^\alpha)_{2,0}\), \(k=R_{2,0}\) and their ordered vector derivatives. They include all traces. For each required constitutive slot choose finite representatives \(a=a_0^{\rm std}+\beta p_{a,1}+\beta^2p_{a,2}\) in these readouts. For propagation the highest unknown second-order jets occur in the classical linearization; keep the known quadratic first-order and first-variation terms. Recompute the readouts from the proposed geometric forms. The unreduced count is 19 slot families: three vector torsions, two spinor torsions with a spinor leg, two curvatures with a spinor leg, four components of \(G_4\) with a spinor leg, and eight of \(G_7\). Neither a Ricci equation nor a gamma-trace equation is appended as a separate constitutive axiom.

### 5. Prove both directions and flatness

First map the geometric Bianchi and constitutive defects into the actual stationary ideal on the realized geometry. For \(J\subset I\) with equal classical image and \(A/I\) already flat over \(D_3\), lifting the equality yields \(I\subset J+\beta I\), hence \(I=J\) by three iterations. This proves equality of residual ideals on the constructed extension. For the converse show that **any** constrained geometry is reconstructed from its body readouts: compare modulo \(\beta\), modulo \(\beta^2\), and finally in \(\beta^2 B\), using the same classical triangular inverse in each layer. No cancellation of \(\beta\) in the arbitrary target algebra \(B\) is available. Construct inverse maps of the universal geometric quotient and the stationary quotient, then deduce geometric flatness. Only at this stage use the two classical mixed-curvature eliminations and the ideal lemma to reduce 19 to 17 constitutive slot families with the two flux equations.

### Existing work and cost

| Work product | Existing input | Remaining work and estimated active time |
|---|---|---|
| Natural pair and chart | The selected \(Z_A\), stationary primitive, characteristic lift and ordinary transports in S3/S4/S8/I7 | Bind the chosen finite sections, reference potential dependence and generated-ideal identities in a single superspace input. 6–12 hours. |
| Resolution and closure | First-order strict natural primitive and the three-layer perturbation argument | Check the actual second-order generators, covariance and all mixed terms. 5–10 hours. |
| Fluxes | First-order seven-form variational current, positive-spectator descent and transgression formula | Write the body currents, descend both fluxes, check signs in the common connection. 6–12 hours. |
| Coframes and readouts | First-order relational pair lemma, finite realization and normal-gauge uniqueness | Apply the quadratic inverse, check flat pair elimination, choose the 19 finite readouts and verify propagation. 8–18 hours. |
| Equivalence and independent review | Full classical Euler inclusion, unrestricted Rarita–Schwinger/Clifford-trace argument and nilpotent ideal lemma | Prove arbitrary-base reconstruction, inverse quotient maps and reduction to 17 families. Independently review the chart, flux signs and use of flatness. 8–16 hours. |

The total is **33–68 active hours** for a proof with finite specified sections, assuming the archived first-order representative and projections remain available. This is an estimate of mathematical and verification work, not CPU time. A demand for expanded component tensors or an entrywise recomputation of the dense sextic primitive requires a separate benchmark at the source-aligned six-factor solve. There is no measured expansion cost justifying a time commitment for that stronger deliverable.

**Measured revision (Item 7a).** The exact sextic body trial builds an entire two-gravitino block in 0.068–0.112 s at the sample medians. Enumerating the full four-metric-polarization grid for this one term at fixed momenta would take 15–25 serial CPU days under this implementation. A separate paired physical projection of the inhomogeneous and homogeneous sources gives zero at the selected coefficient. Allow 8–16 active hours for the natural pair and its source-alignment checks. The revised five-step estimate with finite representatives is **35–72 active hours**. Full component expansion has no measured aggregate cost. [Benchmark, code and receipts](replays/superspace-benchmark.zip)

The principal archived comparison is *project/work/continuation-until-notice-2026-11-04/first-to-second-order-transfer-audit.md* (SHA-256 1869aafd925169f8ebc70f1073638367093150ba6dcec2b955b29a5ff2318f64). It maps Propositions 2, 5 and 6 and Lemmas 3, 4 and 7 of *i8-first-order-construction.tex* to these steps. The source-specific improvement since that audit is the selected component extension written in [ORDER2-PROOF.md](ORDER2-PROOF.md).
