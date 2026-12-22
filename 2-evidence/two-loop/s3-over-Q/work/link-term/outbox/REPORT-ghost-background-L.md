# The SUSY-ghost background has weight zero in the comparison

**[proved] The conditional target stays \(+9/512\).** Under \(r_0\mapsto r=\lambda r_0\), \(r_0^2=-2\), the classical and two-loop coefficients both acquire \(\lambda^6\) in the continued stage-6 endpoint convention. Their ratio \(c\) has weight zero for every \(\lambda\ne0\). The physical exponential supplies a separate phase. The holomorphic coordinate Jacobian introduces no further factor of \(2^5\) per loop. These conclusions use the project’s matched classical action and unit-speed trace. The magnitude uses CPY as an external input. [Running notes](../NOTES-ghost-background.md) · [Independent exact replay](../check_ghost_background_l.py)

**[checked]** I used the named controller sign and pairing comparisons as inputs for the established physical phase. The assignment disclosed the candidate target. The calculations below use no S3 row, modular residue, reconstruction or fit to that target. The arithmetic evaluates the ratio only after the background weights and geometric measure have been obtained.

## 1. Transport of the background and the trace frame

**[proved]** In physical BV coordinates let \(R_\lambda\) multiply a coordinate of ghost number \(g\) by \(\lambda^g\). The metric, three-form and gravitino have \(g=0\). The diffeomorphism, two-form and SUSY ghosts have \(g=1\), the next two form ghosts have \(g=2,3\), and the source dual to a \(g\)-coordinate has degree \(-1-g\). This sends the background \(r_0\,1\) to \(r\,1\). The unshifted master action has degree zero, its vector field has degree one, and \(\hbar\) has degree zero. Differentiating the homogeneous vector field at the background gives
\[
D_r(p)R_\lambda=\lambda R_\lambda D_{r_0}(p).
\]
The same holds for its momentum derivatives. The BV pairing pulls back by \(\lambda^{-1}\). The bracket and the BV Laplacian both have ghost degree \(+1\), so the tree and loop contributions to a QME breaking have the same degree. This transports the family at nonzero background and fixed spacetime momentum. The untwisted fibre \(r=0\) has a different complex. [Michishita, (3.10), (4.4)–(4.9)](https://arxiv.org/html/1606.08171v2) · [Project component map](../../twisted/pi0/README-insertion-map.md)

**[proved]** The code writes \(\psi=rP,\ w_{\rm SUSY}=ru\). Thus the map on the \(P,u\) coordinates uses weights \(g-1\), and on their Darboux duals it uses \(g+1\). All other coordinates retain weight \(g\). Write \(\widetilde R_\lambda\) for this chart version. In the unit-component-ghost section the bottom degrees are \(d_\mu=1,d_\gamma=2,d_\beta=3,d_\nu=0\). For \(\nu\) the moving physical spinor is proportional to \(r\,1\); its coordinate \(u\) is constant. The transferred inclusion at spectator mask \(J\) is
\[
 I_{r,J}^{a}=\lambda^{|J|-d_a}\,\widetilde R_\lambda I_{r_0,J}^{a}.
\]
At the bottom this follows from the physical endpoint equations in §2 and the scalar lifts. Induction uses one differentiated \(D\) for each added spectator. Substitution in the inclusion’s chain equation gives the same \(k_j\) on each exterior generator. Thus \(D_{\rm red}=\bar\partial+d_{\mathbb R}+D_{\rm hol}\) keeps unit Fourier speed, with the same holomorphic differential (\(\beta\to\gamma,\mu\to\nu\) each lowers \(d_a\) by one). The normalized heat kernel, its tree identity and \(\mathcal T_{\rm geom}\) keep their original normalization in this transported frame. [Inclusion and mask recursion](../../twisted/pi0/insertion_map.py) · [Geometric kernel normalization](../../twisted/pi0/outbox/REPORT-pi0-integral.md)

**[checked]** I rebuilt the background dependence of the explicit free symbol from the origin of its terms. Its algebraic matter block and its transpose carry \(\lambda^2\). The Rarita–Schwinger Hessian in \(P,KP\) carries \(\lambda^2\) from the two spinor units. The ordinary gauge derivative rows, bosonic Hessians, and the pure-ghost \(KP\to P\) block have weight zero. In the latter the two background insertions cancel the two chart factors. At a momentum with both holomorphic and spectator components all 1,386 columns passed the ghost-degree identity, with 5,083 nonzero entries of weight zero and 4,596 of weight two. A separate reconstruction of 40 inclusion packets at \(\lambda=2\) verified every one of their 226 nonzero entries. [Replay](../check_ghost_background_l.py)

**[proved]** The six stripping charges are \(q_N=rQ_N\); the pure charge is \(rQ_1\). Their translation anticommutators therefore scale as \(\lambda^2\), even though the reduced differential in its transported basis has unit speed. **[checked]** On transverse physical waves the bare Clifford coefficients are \(-1/4\) for the time charge and \(+1/4\) for the five respective normal charges, with zero cross components. Thus \(C_0=-(r^2/4)\partial_t,\ C_i=(r^2/4)\partial_{b_i}\). In the order \(q_\Omega q_{\iota_1\Omega}\cdots q_{\iota_5\Omega}\), rightmost first, contraction of \(db_1\cdots db_5\,dt\) gives \(v(r)=-\lambda^{12}/64\). A convention rescaling only the six stripping charges changes this intermediate determinant and cancels on return to the trace frame. [Gate A2, (12)](../../two-loop/gateA/GATE-A2.md) · [Stage 6, §2](../../twisted/pi0/outbox/REPORT-pi0-stage6.md) · [Clifford and determinant replay](../check_ghost_background_l.py)

## 2. Endpoints and couplings

**[proved]** Continue the stage-6 reference tops as the physical unit three-form and the odd state \(2r e_5\). For momentum sign \(s=\pm1\), a unit form ghost \(\gamma\) lifts to a three-form of amplitude \(u_C\) determined by \(s\gamma+r^2u_C/16=0\). Its opposite-momentum top has amplitude \(-s\), so the read is \(16\gamma/r^2\). For the vector input the transverse physical gravitino amplitude \(x\) obeys \(rx=-4s\mu\). The \(2r\) in its opposite top cancels the \(1/r\) in \(x\); the read is \(-4\mu\). Hence \(s_\mu=-1/4,\ s_\gamma=r^2/16=-\lambda^2/8\). Choosing a different top-state normalization merely rescales the external fields if used on both sides. [Stage 6, §1 and endpoint equations](../../twisted/pi0/outbox/REPORT-pi0-stage6.md)

**[proved]** A degree-zero local action vertex evaluated on unit ghost inputs with six spectator slots has weight \(6-\sum d_a\). For the kinetic term the spectator derivative occupies one slot, giving \(5-d_\mu-d_\gamma=2\). Equivalently, the pairing has six spectator slots and degree \(-1\). The BF, CS and characteristic vertices have respective weights \(6-(1+1+2)=2,\ 6-3\cdot2=0,\ 6-(4+2)=0\). This also applies to the completed characteristic seed: each transported lower attachment composes homogeneous maps. On the stage-8 physical packet the four one-spectator metric lifts and the two-spectator three-form lift all have weight zero on their bosonic components. [Stage 7 Einstein control](../../twisted/pi0/outbox/REPORT-pi0-stage7.md) · [Stage 8 completed seed](../../twisted/pi0/outbox/REPORT-pi0-stage8.md)

**[checked]** The table uses \(B=\beta\kappa\) independently of the ghost background, \(w=W^{-1}\), \(b_{\rm tw}=K_5W^2/G^3\), and \(\hbar_{\rm eff}^2=\hbar_s^2G^3U/W^6\), with \(\hbar_s=2\kappa_{11}^2\hbar_{\rm phys}\). The tabulated \(G\) is the stage-6 oriented BF coefficient. The seven-BF conversion of the package loop is counted once in the target equation. A simultaneous change of the reference BF orientation changes neither \(G^{12}\) nor any weight. [Unit audit, §§2–3](../../audit-units/AUDIT-units.md) · [BF orientation](../../strategy/agent-B/outbox/RESPONSE-020.md)

| Quantity | Unit component ghosts, weight in \(\lambda\) | Trace frame including endpoints, value at \(r_0\) | Trace-frame weight | After dividing the action by \(v\), weight at fixed \(\hbar_s\) |
|---|---:|---:|---:|---:|
| \(W\) | 2 | \(-1/128\) | 4 | \(-8\) |
| \(G\) | 2 | \(+1/512\) | 4 | \(-8\) |
| \(U\) | 0 | \(-1/512\) | 6 | \(-6\) |
| \(K_5\) | 0 | \(+B/256\) | 2 | \(-10\) |
| \(b_{\rm tw}\) | \(-2\) | \(32B\) | \(-2\) | \(-2\) |
| \(\hbar_{\rm eff}^2/\hbar_s^2\) | \(-6\) | \(-64\) | \(-6\) | 18 |

**[proved]** For the coefficients of the released tensors,
\[
 C=K_5^3U^4w/G^5,\qquad L=\hbar_s^2\mathcal T\,(-G)^7U^5w^{13},\qquad
 -C/L=\frac{K_5^3W^{12}}{\hbar_s^2\mathcal T\,G^{12}U}.
\]
The powers on \(C,L\) are \(3(2)+4(6)-4-5(4)=6\) and \(7(4)+5(6)-13(4)=6\). With unit component ghosts both powers would be \(-12\), also obtained directly for a ghost-number-one ten-leg breaking by \(1+6-(1+9\cdot2)=-12\). Multiplying by the nine one-form endpoint factors adds 18 to each weight. Equivalently \(b_{\rm tw}^3\) and \(\hbar_{\rm eff}^2\) both have weight \(-6\). This proves weight zero for their ratio. Only rescaling the action by \(1/v\) leaves a spurious \(v^{-2}\) in the ratio. Either return to trace coefficients or use \(\hbar_s/v\) with the stripped action. [Classical and loop powers](../../strategy/agent-B/outbox/RESPONSE-020.md)

**[checked]** The following controls use the independent signed determinant and rational arithmetic, with \(\chi=\lambda^2\). In the last two rows both multipliers change sign. The \(r'=+1\) test goes from an imaginary background to a real one in the complexified BV theory.

| \(\chi\) | \(v\) | \(C/C_0\) | \(L/L_0\) | \(c/c_0\) |
|---:|---:|---:|---:|---:|
| \(4\) | \(-64\) | 64 | 64 | 1 |
| \(1/9\) | \(-1/34012224\) | \(1/729\) | \(1/729\) | 1 |
| \(-1\) | \(-1/64\) | \(-1\) | \(-1\) | 1 |
| \(-1/2\) | \(-1/4096\) | \(-1/8\) | \(-1/8\) | 1 |

## 3. The physical phase and the complex-volume question

**[proved]** The imaginary \(r\) enters the ghost shift, spinor coordinates and charge restoration. It drops out of the ratio before choosing a physical weight. By contrast, the physical CS phase \(U,K_5\mapsto iU,iK_5\) multiplies \(K_5^3/U\) by \(i^2=-1\). A common phase on \(W,G\) cancels in \((W/G)^{12}\). The two effects are independent in the comparison: setting \(r'=+1\) by transport leaves the physical exponential and its phase intact. Changing just the sign of \(r\) has no effect on any entry of the coupling table. **[reported]** The controller’s matched physical exponential gives \(\mathcal T_{\rm phys}=-\mathcal T_{\rm geom}\), where the joint geometric constant is \(- (2\pi i)^{-10}/243=+1/(2^{10}3^5\pi^{10})\). Putting the phase in \(\mathcal T_{\rm phys}\) already accounts for its effect on the couplings. [Physical pairing comparison](../../orientation/COMPARISON-pairing.md) · [Joint sign, FINAL](../../orientation/COMPARISON-sign.md)

**[proved]** For \(z=a(x+iy)\), in a real orthonormal spatial plane, \(d\bar z\wedge dz=2ia^2 dx\wedge dy\). The package Witt metric \(e\cdot f=1\) fixes \(a^2=1/2\) for the conjugate orthonormal choice. The determinant is \(i\) per plane; using \(dz\wedge d\bar z\) changes its sign. The five-plane reordering between paired and grouped holomorphic/antiholomorphic blocks takes ten transpositions. The overall spatial Jacobian has modulus one in this frame. Writing \(z'=x+iy\) gives the familiar \(-2i\) with \(dz'\) first. In those coordinates both members of each normalized coframe pair carry \(1/\sqrt2\), so the magnitude factor is \(2^{-5}\) on the ten-form. The apparent \(2^5\) cancels. The unit-modulus phase is already in the real-to-holomorphic weight comparison above. [Referenced pairing analysis, §§3–6](../../orientation-F/outbox/REPORT-pairing-F.md)

**[checked]** The tree-identity kernel supplies a separate density check. For \(u=\bar z/(2T)\), \(du\wedge dz=(ia^2/T)\,dx\wedge dy\) at fixed \(T\), while \(\int_{\mathbb R^2} e^{-zu}\,dx\,dy=2\pi T/a^2\). Their product is \(2\pi i\) independently of \(a\). In a passive coordinate change the dual current and holomorphic momenta scale inversely, and the same external momentum delta is stripped on both sides. The two residual cycles use the same kernel normalized on each edge. Thus §7 of the unit audit contributes no extra \((2i)^{\pm5}\) per loop in these conventions. An independent rescaling of the physical measure would be a different input. [Heat-kernel conventions](../../twisted/pi0/outbox/REPORT-pi0-integral.md) · [Wang–Williams, Definition 3.10](https://arxiv.org/html/2407.08667v1) · [Nine Gaussian controls](../check_ghost_background_l.py)

**[checked]** With the trace values in the table, \(K_5^3(W/G)^{12}/U=-2^9B^3\). Use the previously sealed \(B=2\alpha\) and CPY’s external normalization \(\alpha^3=\hbar_{\rm phys}^2\kappa_{11}^4/(2^{29}\cdot27\,\pi^{10})\). Substituting the physically phased \(\mathcal T\) and \(\hbar_s\) gives \(c_\star=+(2^{12}2^{10}3^5)/(4\cdot2^{29}\cdot27)=+9/512\). No residual power of \(r,\ r^2\) or \(i\) is missing. [Sealed classical normalization](REPORT-classical-sign-C.md) · [Chester–Pufu–Yin, (1.3) and footnote 9](https://arxiv.org/html/1804.00949v3)

**[proved] Scope.** The covariance established here concerns the nonzero pure-spinor line and the transported BV complex, its normalized propagator, vertices and coherent field and source units. A constant linear coordinate Jacobian cancels in connected coefficients normalized by the vacuum functional. Substituting a new background into selected coefficients while freezing the remaining lifts does not transport this system. The calculation determines the contribution of the background to the specified two-loop comparison. A new physical regulator or finite source normalization outside that comparison requires its own matching. **[reported]** The interacting transfer hypotheses and the renormalized link remain project premises. [Status addendum](../../twisted/shared/TWISTED-STATUS-ADDENDUM-03.md)

**[checked]** SHA-256 of the verified replay source: `12248e65a8a28ff0fa0c05262f124f64271474bcc288987ce49ea631a8fc6932`.
