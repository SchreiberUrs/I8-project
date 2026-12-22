# Overall normalization — magnitude confirmed, opposite sign in the ordered heat-kernel integral

**checked** — The ten complex trace factors and the cycle-lattice conversion give \(T_{\rm split}=(2\pi i)^{-10}/243=-1/(248832\pi^{10})\) when the holomorphic and real residual forms are multiplied in the separated order used in REPORT-pi0-integral. When the six-form heat kernel is multiplied **edge by edge** and the spectator variables are integrated **vertex by vertex** in the stated order \((\bar z_1,\ldots,\bar z_5,s)\), the joint integral has an additional minus. Its multiplier of the package graph is
$$
T_{\rm joint}=-T_{\rm split}=+1/(248832\pi^{10}).
$$
**proved** — The minus is the permutation of one real cycle differential past five holomorphic cycle differentials. **checked** — A direct joint determinant finds it on all five theta shapes. A direct marked-propagator calculation finds it with three different heat-edge placements.

**conditional** — Keep the released classical column, the physical coupling and frame inputs of the unit audit, the positive QME defect, and the joint kernel order above. With matched lower terms, the cancellation target becomes **\(c=-9/512\)**. If \(c=+9/512\) holds over the coefficient field in question, the projected loop term in these conventions has the same sign and size as the classical term. Their sum is twice the latter. With the separated sign convention and a compensating minus elsewhere in the matching, the previous target \(+9/512\) is recovered. **open** — An independently normalized physical CJS marked pushforward has not fixed which full comparison applies. The first-prime S3 result was known and was used only to state the consequence.

## 1. Single-complex trace and absolute magnitude

**proved** — In the stated complex orientation \(\int d\bar z\wedge dz\,e^{-|z|^2/(2t)}=4\pi i t\). A unit tree heat edge therefore carries \(du/(2\pi i)\) with \(u=\bar z/(2t)\). Its real factor is \(dw/\sqrt{\pi}\) with \(w=s/(2\sqrt t)\). The root removes one common vertex. For 13 edges and 12 vertices the integral cut lattice has rank 11 with a unimodular spanning-tree minor. Gaussian integration removes 11 tree normalizations per complex direction, leaving two per direction and ten overall. The primitive path rows are \((1,0),(0,1),(-1,-1)\). Their common change to the package rows is the matrix with rows \((-2,1),(1,-2)\). It has determinant \(+3\), hence \(D_B=+3^5 D_Z\) in the specified ten-column order. These facts give the magnitude and the phase \(i^{-10}=-1\) before combining the real and holomorphic forms. [Package determinant](../../strategy/agent-B/stages/package-v1.1/i8theta.py) · [Connected-graph conventions](../../twisted/pi0/outbox/REPORT-pi0-integral.md)

**checked** — I inspected the published Gwilliam–Williams text directly. Definition 3.6 uses the positive equivariant QME defect, Lemma 3.8 uses a short heat edge, Proposition 3.9 gives the charge anomaly, and Appendix B, Lemma B.1 gives one ordered wheel the coefficient \(1/((d+1)!(2\pi i)^d)\). In one dimension the finite-time jet integral in units of \(1/(2\pi i)\) is \(1/(1+\epsilon/L)-1/2\), tending to \(+1/2\). Independently, shifting the \(d\) scaled Schwinger times by one and integrating the resulting \((d+1+\sum v_i)^{-d-1}\) successively gives \(1/(d!(d+1))\). This agrees with the ordered five-dimensional coefficient. The wheel has a single cycle and no real normal factor. It cannot detect the exchange of real and complex differentials on two cycles. [Published paper, pp. 179–181 and 232–233](https://brianrwilliams.github.io/papers-for-website/higherkm.pdf)

**proved** — The normalized real three-strand theta maps \((s,T_A,T_B)\) at fixed \(T_C>0\) into its three Gaussian coordinates \(s/(2\sqrt{T_r})\). For \(s\ne0\) this parametrizes the positive and negative octants. Its Jacobian is positive in the displayed order and contains \(s^2\). The normalized mass is \(2/8=1/4\). The subdivided graph reduction uses the three path totals. Its real scalar period is already included in the package. A sign issue in multiplying differential forms leaves this magnitude unchanged. [Package scalar moments](../../strategy/agent-B/stages/package-v1.1/i8theta.py)

## 2. The exterior order of a connected theta

**proved** — Start with the extended heat form on each edge in the order \(du^1_e\cdots du^5_e\,dw_e\). Use that same six-component order at each relative vertex. Splitting the *edge index* by the same cut/cycle basis in all six components contributes its orientation to the sixth power. In cut-first order the relative vertices are integrated in complete blocks of six. The residual order is consequently
$$
(A_1,A_2,A_3,A_4,A_5,A_s,\ B_1,B_2,B_3,B_4,B_5,B_s).
$$
The factorized expression \(D_Z\) times the positive real two-form uses \((A_1,\ldots,A_5,B_1,\ldots,B_5,A_s,B_s)\). This permutation has five inversions. Placing the real two-form before the ten-form gives the same answer since \(2\cdot10\) is even. Reversing the cycle basis on *all* six components also leaves the comparison unchanged. A tree has no residual block and picks up no such sign. [Edge form in Wang–Williams, Lemma 3.11](https://arxiv.org/html/2407.08667v1#S3.SS2)

**checked** — REPORT-pi0-integral multiplies the complex current area by the positive real two-form in equation (1). REPORT-pi0-T and the earlier A-T commitment check the two oriented contour variables and the real octant separately. Each of those separate signs agrees with the calculation above. I found no joint exterior permutation in their stated conversion. A declaration of a different determinant-line identification would have to supply its signed map when the two expressions are compared. [π0 integral](../../twisted/pi0/outbox/REPORT-pi0-integral.md) · [π0 calibration](../../twisted/pi0/outbox/REPORT-pi0-T.md) · [A's earlier commitment](../../twisted/shared/sign-check/A-T.json)

## 3. Direct Gaussian and marked-kernel checks

**checked** — I used the five pre-S3 labelled momentum fixtures and wrote a standard-library rational calculation. Set all edge times to one. Let \(B\) be the \(13\times11\) tail-minus-head incidence matrix with the right hub deleted, \(G=B^tB\), \(U=\det G=ab+bc+ca\) for path lengths \(a,b,c\). At the Gaussian mean the five complex currents are \(q=BG^{-1}k\), where \(k\) lists the momenta at the eleven non-root vertices. This substitution is exact for a polynomial in the antiholomorphic variables because their Gaussian self-contractions vanish. The real vertex coordinates \(x\) in rescaled units have covariance \(G^{-1}/2\). Use the 12 time tangents “totals A,B at fixed C, then ten increasing cumulative fractions.”

**checked** — The direct matrix has 78 rows, six per **edge**, and 78 columns, six per **relative vertex** followed by the 12 time tangents. In channel \(d\) its spatial entries are \(B_{ej}\delta_{dg}\). Its time entries are \(-q_{ed}\,dt_e\) for a complex channel and \(-(Bx)_e\,dt_e/2\) for the real channel. The determinant is homogeneous quadratic in \(x\), since the real block has 13 rows and only 11 real spatial columns. An exact rank-one decomposition of \(G^{-1}/2\) integrates it. The compared separated value in the same units is \(D_Z\,c\,\prod_{r}r^{r-1}/(8U)\), with the product taken over the three path lengths with multiplicity. Common Gaussian factors have been removed in both columns. The displayed check takes a unit vertex numerator to isolate the measure. For the actual graphs the holomorphic numerator is evaluated at the same currents and multiplies both sides.

| Shape | Primitive momentum determinant | Joint 78-dimensional coefficient | Separated coefficient |
|---|---:|---:|---:|
| **checked** 166 | 616 | −581986944 | +581986944 |
| **checked** 256 | −2688 | +4898880000/13 | −4898880000/13 |
| **checked** 346 | −288 | +17915904 | −17915904 |
| **checked** 355 | 2227 | −7829296875/88 | +7829296875/88 |
| **checked** 445 | 6072 | −1214400000/7 | +1214400000/7 |

**checked** — To test the link to BV marking without using the 78-dimensional extended determinant to construct the answer, I evaluated the ordinary marked 166 integrand on a sheet of fixed marked edge time. The marked edge contributes its full spatial six-form. Each other edge contributes its five-form obtained by contracting its spatial six-volume with \((q^1,\ldots,q^5,(Bx)_e/2)\). Wedge these forms in edge order and integrate the resulting **66-dimensional** determinant using the same covariance. Marks 1, 2 and 13 gave \(+77/48,-77/48,+77/48\). After their respective cofactors and the independently evaluated chart determinant \(-362797056\), all three give **−581986944**. This tests the ordinary propagator versus the extended kernel and the orientation of the projective sheet. [Exact replay](../check_normalization.py) · [Fixture specification](../../twisted/shared/theta-tests/README.md)

## 4. Entry into the master equation

**proved** — With \(QP_{\epsilon,L}=K_\epsilon-K_L\), the BV contraction commutator in the positive-defect convention gives
$$
(Q+\hbar\Delta_L)e^{\hbar\partial_P}
  =e^{\hbar\partial_P}(Q+\hbar\Delta_\epsilon).
$$
The short heat insertion therefore enters with a plus. Equivalently, Wang–Williams (67) has \((-1)^{13}\) multiplying the oriented boundary, whose lower part is minus the positive projective face. The two signs give a plus. In the classical curvature the cross term of \(\{I,I\}/2\) gives the mixed sewing once with a plus. This specifies the comparison as \(C\,NP+L\,NA_B=0\) in the common orientation and with the link matched. [Wang–Williams, §3.3.1](https://arxiv.org/html/2407.08667v1#S3.SS3) · [Classical sewing convention](../../strategy/agent-B/outbox/RESPONSE-007a.md)

**proved** — With mark 1 the 12 factors \(-dt_e\wedge P_e\) supply a positive common sign. Moving their differentials past the other unmarked five-forms gives \( (-1)^{5{12\choose2}}=+1\). The thirteen odd species contractions cross the twelve odd spatial kernels with sign \((-1)^{78}=+1\) for the first mark. For mark \(m\), this becomes \((-1)^{m-1}\), the sheet cofactor. The remaining species permutation is the package's \(\sigma\). Its chart factor is already present on both sides of the comparison. None supplies a second common minus in these conventions. [Wick and chart conventions](../../twisted/pi0/outbox/SIGNS-theta.md)

## 5. Classical and loop units

**reported** — The unit audit and A's separate component measurements give speeds \((+1/2,-1/2,\ldots,-1/2)\) in their specified charge order, dual restoration \(v=-1/64\), and kinetic coefficients \(W_{\rm trace}=-1/128=vW_{\rm Gate}\). I used the measured frame and the matched vertex units as inputs. The CPY value of \(\alpha\) is an external conditional input. [Unit comparison](../../audit-units/COMPARISON-units.md) · [Frame measurement](../../strategy/agent-A/outbox/RESPONSE-056.md)

**checked** — In the Gate four-creator convention use \((W,G,U_J,K_5/\alpha)=(1/2,-1/8,-1/8,1/2)\) with \(G_\theta=-G\). Multiply *each* coefficient by \(v\) in the trace frame, holding the physical \(\hbar\) fixed. The classical term \(K_5^3U_J^4/(G^5W)\) scales by \(v\) and the loop term \(4(-G)^7U_J^5/W^{13}\) by \(v^{-1}\). With \(\hbar_{\rm phys}^2\kappa_{11}^4/\pi^{10}\) removed, the CPY input gives \(\alpha^3=1/(2^{29}\cdot27)\) in these stripped units. Dividing out the common external conversion gives the following independent rational checks. [BF sign derivation](../../strategy/agent-B/outbox/RESPONSE-020.md) · [Unit reconstruction](../check_normalization.py)

| Unit action and pairing | Classical \(C\) | Loop \(L\) | Cancellation target \(-C/L\) |
|---|---:|---:|---:|
| **checked** Separate residual forms | −1/55296 | +1/972 | +9/512 |
| **checked** Joint edge/vertex order | −1/55296 | −1/972 | −9/512 |

**conditional** — With the joint order and \(c=+9/512\) the projected coefficient is \(-1/27648\), twice the classical coefficient. If physical matching gives the normalized marked source another factor \(\xi\) relative to this joint order, the target is \(-9/(512\xi)\) at fixed classical units. Determining \(\xi\) requires a normalized source-complete physical pushforward, or an independently signed nonzero physical two-loop comparison after the other terms are controlled. The relative charged-leg sign established in the first orientation report applies in both cases.

**checked** — The original first-prime target was +72. The frame-corrected +9/512 was obtained after that readout and registered prospectively for the second prime. The present sign test used no measured residue, production vector or fitted coefficient. No CJS measure comparison or fresh charge-speed experiment was performed. The executable used one CPU at niceness 19. Reproduce with `nice -n 19 taskset -c 0 python3 -IB check_normalization.py` from the orientation folder. [Preregistration addendum 04](../../twisted/shared/PREREGISTRATION-S3-ADDENDUM-04.md) · [Status addendum 02](../../twisted/shared/TWISTED-STATUS-ADDENDUM-02.md) · [Second-prime registration](../../twisted/shared/PREREGISTRATION-S3-ADDENDUM-05.md)
