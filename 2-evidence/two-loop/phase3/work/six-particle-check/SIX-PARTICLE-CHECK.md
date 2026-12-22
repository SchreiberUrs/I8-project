**PASS.** On the specified six-particle NS–NS state, \(105(B_3-P_3)+\pi^2(B_2-P_2)=0\) exactly. The two residuals are individually nonzero:
\[
 B_2-P_2=\frac{132255669432375}{8192}\pi^4,\qquad
 B_3-P_3=-\frac{8817044628825}{57344}\pi^6 .
\]
The denominators differ by 7 and the numerators by 15. The measured classical and hard-circle coefficients therefore require the same remaining IIB contact normalization.

# Six-particle check of the compactification prediction

| Complete six-state read | Exact value |
|---|---:|
| \(B_2\), fixed eleven-dimensional classical branch | \(1219454416688625\,\pi^4/64\) |
| \(B_3\), nonzero circle modes of one-loop CJS | \(9032995679175\,\pi^6/224\) |
| \(P_2\), IIB particular solution at genus two | \(155957909666711625\,\pi^4/8192\) |
| \(P_3\), IIB particular solution at genus three | \(2321263938497625\,\pi^6/57344\) |

## T1. Definition, normalization and scope

**States and units.** All legs are outgoing. Use \(s_{ij}=\langle ij\rangle[ij]\), \(s_I=\sum_{i<j\in I}s_{ij}\), and take the unit tensor-product state on each leg. The scalar \(S\) is the left negative-helicity vector times the right positive-helicity vector. Legs 5 and 6 are both \(S\). Strip the momentum delta function, the common tree phase, the Einstein coupling \((\kappa/2)^{n-2}\), the common dimensionful fourteen-derivative conversion and \(y^{3-2g}\), with \(y=\mathrm{Im}\,\tau\). Fix the remaining convention by \(M_4^{\rm EH}=\langle12\rangle^4[34]^4/(stu)\) and \(M_4^{(14)}=c_g\langle12\rangle^4[34]^4 stu\). In these units
\[
 c_2=\frac{\pi^4}{30720},\qquad c_3=\frac{\pi^6}{8709120}.
\]

**Four-point calibration.** The cubic of the gamma-function logarithm in the Virasoro–Shapiro amplitude gives \(2\zeta(3)(\alpha'/4)^3\) for the tree \(R^4\) coefficient. The genus-one coefficient in the same residue convention is \(4\zeta(2)(\alpha'/4)^3\) after removing the genus power. Equivalently the two terms in the constant Fourier mode of the weight-\(3/2\) Eisenstein series are \(2\zeta(3)y^{3/2}\) and \(4\zeta(2)y^{-1/2}\). Thus the measured branch has \(\lambda=\pi^2/96\) in common units. I used the project's physical matching of \(b\) at first order. Varying \(b\) independently changes this experiment. [Four-graviton normalization](https://arxiv.org/abs/1308.6567) · [Characteristic term](https://arxiv.org/abs/hep-th/9505053)

The regular classical Ward row gives \(A=-517/21797097154560\) on double first-order sewing and \(H=517/6539129146368\) on the unit second-order continuation. I reconstructed the two entries from the 80 triple-channel samples, the two angular kernels and the 120 original-tag pair fragments at \(z=2\). Thus \(c_2/\lambda^2=-A/H=3/10\). A separate neutral-polarization calculation below also recovers this ratio. The independent string four-point value \(24\zeta(2)^2/(5\cdot4^6)\) gives the same \(c_2\). [Released theorem](../../../I8/1-papers/src/order-two/appendices/superspace-theorem.tex) · [Genus-two integral](https://arxiv.org/abs/1405.6226) · [Native-data reader](classical_calibration.py)

For the four-point circle calculation, \(2\kappa_{11}^2=(2\pi)^8\ell_P^9\). The mode measure and ten-dimensional Gaussian give \(\kappa_{11}^2/[2\pi R(4\pi)^5]=\pi^2\ell_P^9/(16R)\). At zero momentum the continued nonzero-mode sum gives \(2\Gamma(-1+\epsilon)\zeta(-2+2\epsilon)\to\zeta(3)/\pi^2\), using the zeta functional equation, with an additional \(R^{-2}\). Three box simplexes have total volume \(1/2\). Matching the resulting \(\zeta(3)\ell_P^9/(32R^3)\) to the sphere and matching the Einstein residue give \(\alpha'=\ell_P^3/R,\ g_s^2=(R/\ell_P)^3\). At cubic order the radial integral is \(\Gamma(2)\), the mode factor is \(2R^4\zeta(4)\), the Taylor factor is \(1/3!\), and the three box moments sum to \(stu/2016\). Their product gives \(\pi^6\ell_P^9R^3stu/8709120\), agreeing with the independently normalized string coefficient \(4\zeta(6)/(9\cdot4^6)\) in stripped units. [Compact box](https://arxiv.org/abs/hep-th/9707134) · [Genus-three normalization](https://arxiv.org/abs/1308.6567)

**The IIA/IIB comparison.** Both vectors in each NS–NS wave and all momenta can be chosen in the same four-plane. At fixed \(g\) internal momenta, chiral splitting gives one target-space tensor for each side. Reversing one GSO chirality changes its orientation-odd part. A single unpaired ten-dimensional epsilon tensor needs ten independent vectors. Metrics contracting two of its indices give zero, and pairs of epsilons reduce to metrics. The chiral block has at most \(4+g\) available directions. The chirality difference vanishes before momentum integration for all genera in the brief. This establishes equality of the *physical string amplitude on these states*. The hard KK computation below uses the CJS multiplet. At relative weight twelve a ten-dimensional massless loop would need a weight-four insertion, absent in this theory. Physical tree exchanges are included in all four reads. [Fixed-loop-momentum chiral splitting](https://online.kitp.ucsb.edu/online/scamp17/dhoker/pdf/Dhoker_ScAmp17_KITP.pdf) · [NS insertion construction](https://arxiv.org/abs/hep-th/0501196)

**Why the common normalization cancels.** In Green–Wen's basis the descendant cubic is \(O_1\) and the independent soft-null cubic is \(O_2\), as defined below. At zero background RR axion the two maximal-charge conjugates have a common real perturbative coefficient. For an independent check on the sign and genus ratio, apply their weight-lowering equation (3.30) to \(y^x\). The multiplier on the left is \((x-2)/2\). Subtract one half of (3.29) from (3.28), divide by this multiplier, and normalize the \(x=1\) coefficient to \(\zeta(2)\zeta(3)\). The tree coefficient cancels. For \(x=-1,-3\) the result is
\[
 d_2=-4\zeta(2)^2/15=-\pi^4/135,\qquad
 d_3=\zeta(6)/15=\pi^6/14175.
\]
A common multiplicative convention for the modular form and a common conversion of its vertex to unit external states enter only through their product. Since \(d_3/d_2=-\pi^2/105\), the proposed matches require the stated zero. This elimination leaves the absolute IIB contact coefficient free. It does not eliminate arbitrary independent shifts of the classical or KK sextics. Both of those are measured here. [Green–Wen, §§3.2 and 6](https://arxiv.org/html/1904.13394)

## T2. The component calculation

### Kinematics and physical residues

Write \(h=\langle12\rangle^4[34]^4\), \(A=\sum_{i<j}s_{ij}^3\) and \(T=\sum_{i<j<k}s_{ijk}^3\), counting all twenty triples. Green–Wen's two cubics are
\[
 O_1=(10A+3T)/32,\qquad O_2=2A-T=6\,\mathrm{Haf}(s).
\]
In particular their \(O_2\) has the opposite sign to the memo's \(K=T-2A\). On the specified integer spinors, direct determinants give \(\sum_i\lambda_i\tilde\lambda_i^t=0\), \(\langle12\rangle=9,\ [34]=15,\ h=332150625\), and
\[
 \mathrm{Haf}(s)=-47781576,\quad O_1=525096513/2,\quad O_2=-286689456 .
\]
The fifteen pair masses in lexicographic order are \(81,729,-576,-225,-9,81,-9,-144,-9,-225,-441,-144,729,81,81\). The ten triple masses containing leg 1 are \(891,-504,-288,63,-72,63,576,-72,-504,-153\). Complements give the other ten. All physical channels are regular and \(hO_2=-95224081991310000\) detects the contact.

Every massless residue of the **selected component** vanishes. In four-dimensional on-shell superspace each left flavour occurs four times and each right flavour twice. At four points every flavour occurs twice. A \(4\times4\) sewing removes one occupation per flavour and would leave three of each. At five points each flavour occurs two or three times. At three points all eight have the same degree, one or two. A \(3\times5\) sewing therefore cannot leave a spread of two. This reasoning applies on both complex collinear branches and includes the internal multiplet. The replay independently enumerates all 256 internal states on every pair and triple partition. Off-shell exchange diagrams can have regular pieces. The reconstruction uses the complete Ward amplitude, including these pieces.

For this extreme left/right occupation the Ward line has one independent tensor, the product of four ordinary and four Fourier-dual supermomentum delta factors. Its selected component is \(h\). The coefficient is Bose symmetric. Changing the negative and positive graviton test legs removes apparent divisors introduced by stripping \(h\). Locality and the residue calculation leave a degree-six momentum polynomial. On three-plane momenta the symmetric cubics span \(O_1,O_2\) (conservation reduces the cubic graph sums to \(A,T\)). Its one-soft image is \(O_1\to\tfrac12\sum_{i<j\le5}s_{ij}^3\), \(O_2\to0\). A second soft reduction gives \(O_1\to3stu\). Write each requested amplitude as \(hc_g(aO_1+bO_2)\).

### Scalar normalization and soft data

Let \(Y=e^{-2\phi_4}\), \(V\) the six-dimensional spectator volume in string units. Reduction of a genus-\(g\) fourteen-derivative term gives \(V e^{(2g-2)\phi_{10}}e^{-10\phi_4}=Y^{6-g}V^g\). Directly for the classical branch, the four-dimensional Einstein coefficient scales as the sixth power of the eleven-dimensional spectator seven-volume, \(V_7\propto Y^{2/3}V^{1/3}\). For the hard box there is the extra \(R^3\propto V/Y\). These give the two exponents 4 and 3 of \(Y\), respectively, without matching either six-state amplitude to string theory.

In a unit disk coordinate \(z\) for the four-dimensional NS axiodilaton, \(Y/Y_0=(1-z\bar z)/[(1-z)(1-\bar z)]\). The Einstein kinetic term gives the canonical complex fluctuation \(2z/\kappa\). The \(S\) polarization is this complex state up to the common conjugation/phase convention. On the holomorphic axis a power \(Y^x\) gives first and second soft coefficients \(x\) and \(x(x+1)\). This is the background derivative for external normalized amplitude states. The axion translation leaves the quartic invariant. Thus \(a=x(x+1)/3\), equal to \(20/3,4\) at the two genera. For the ten-dimensional IIB unit axiodilaton \(Z\), keep the Einstein spectator metric fixed. Its exponent is \(x_Z=3-2g\). The \(ZZ\) descendant has \(a_Z=x_Z(x_Z+1)/3\), including its genus-two zero. The four-dimensional \(S\) and ten-dimensional \(Z\) are different complex scalar states. [Scalar soft identities](https://arxiv.org/abs/1505.05861) · [Modular descendant](https://arxiv.org/html/1904.13394)

### Direct hard-circle amplitude \(B_3\)

Fix the seven loop-momentum components \(q\) perpendicular to the external four-plane, six continuous and one quantized. Propagators and internal states then fit in five momentum dimensions. The two-derivative state sum has the \(USp(8)\) of five-dimensional maximal supergravity, with symplectic form \(\Omega(q)\) in the four-dimensional flavour eight. For a decomposable scalar \(X=v_1\wedge\cdots\wedge v_4\) repeated twice against four gravitons, all symplectic pairings are proportional to \(\operatorname{Pf}(\Omega(v_i,v_j))^2\). This follows by restricting the contractions to the four \(v_i\) and alternating twice. Hence one nonzero such scalar read determines the *shape* for every \(X\) at fixed \(q\). The angular and state factors are independent of external Mandelstams. [Five-dimensional maximal supergravity](https://arxiv.org/abs/hep-th/0412173)

Use the internal metric state \(h_{zz}=e_z\otimes e_z\) with \(e_z^2=0,\ q\cdot e_z\ne0\). Its charge two under rotation of the internal polarization plane selects the exterior product of the four positive half-weight flavours, so it is decomposable. Suppress one direction perpendicular to \(q,e_z\) and the external plane. The full eleven-dimensional massless state sum becomes the IIA state sum, and these external waves are metric waves. In each local one-loop Yang–Mills copy the two \(e_z\)'s can contract only with loop momentum. A hexagon has rank at most two, a pentagon at most one and a box rank zero. The surviving hexagon term is \((e_z\cdot q)^2 t_8(F_1F_2F_3F_4)\) up to the common vertex convention. The two insertions must both use their loop-momentum vertices. A collapsed-edge term consumes two powers in an inverse propagator and cannot saturate the two \(z\) indices. Chiral epsilon terms vanish by dimension. This also explains why the surviving numerator is independent of cyclic order. Squaring the four-field tensor gives \(h\) in the gauge verified below. This reduction includes graphs with attached massless trees through the lower-polygon terms of the local representation. [Local six-point numerators, §§4 and 6](https://arxiv.org/abs/2211.00638)

For each of the 60 unoriented cyclic orders \(\sigma\), let \(X_\sigma=\sum_{a<b}u_a u_b\,s_{\sigma[a:b]}\) on the unit six-parameter simplex, using the legs between the two propagators. Its cubic moment is
\[
 M=\sum_{\sigma}\int_{\Delta_5}X_\sigma^3
   =\frac{O_1}{6048}-\frac{O_2}{967680}.
\]
One evaluation expands the multinomial and applies \(\int_{\Delta_5}u^\nu=\prod\nu_i!/(5+|\nu|)!\). Independently fix one point on a unit circle and integrate the other five unordered. Here \(X=-\tfrac12\sum s_{ij}U(t_i-t_j)\), \(U(t)=\{t\}(1-\{t\})-1/6\). Its mean vanishes. The only surviving cubic graphs have three parallel edges or form a triangle. Both centered moments are \(-1/3780\), by integration on the interval and on \(0<y<x<1\). The reversal factor \(1/2\) gives \(M=(3A+T)/60480\). At the given point both computations give \(6118983/140\).

Two zero insertions reduce this unoriented sum to the three-box moment \(stu/2016\). Two physical \(S\) insertions multiply its coefficient by \(3\cdot4=12\). There is a loop-side check on the factor. The Einstein-frame mass is proportional to \(Y^{-1}q_6^2+V^{-1}q_{11}^2\) in fixed spectator units. Varying the holomorphic NS scalar inserts \(q_6^2\), with no quadratic mass vertex since \(Y^{-1}\) is linear on that axis. The six-dimensional Gaussian gives \(\langle(q_6^2)^2\rangle=6\cdot8/(4t^2)=12/t^2\). The two extra insertion times give \(t^2\). Consequently
\[
 B_3=hc_3(12\cdot2016)M=hc_3(4O_1-O_2/40).
\]

### Ward reconstruction of \(B_2,P_2,P_3\)

The following calculation uses four- and five-point data, normal rotations and six-point locality. It uses no seven-point scalar-transport equation. The six-point sphere matrix serves as an independent check on a quantity also reconstructed from five points.

**Which four-dimensional data are needed.** For a cubic \(aO_1+bO_2\) use the linear functional \(D=b+5a/32\). On a general projected amplitude it can be defined by evaluating at the two three-plane points in `tree_projection.py` and taking the same linear combination of the two evaluations. Thus it can be applied to the full Ward tensor before restricting to any one homogeneous charge. It kills the all-triple sum \(T=4O_1-5O_2/8\).

At six points the local fourteen-derivative four-dimensional Ward spectrum in \(SU(8)\) Dynkin labels is
\[
 [0200000]\;+\;[0000020]\;+\;2[0002000]\;+\;[0100010].
\]
At five points it is a single \([0001000]=70\). For the count, factor the two multiplication and two contraction supercharges per flavour. The remaining leg space has dimension \(n-4\). At spread \(14-8=6\) the leg partition is \(\tau=(6,6,\rho,0,0)\) with \(|\tau|=nq\); the residual flavour partition is the transpose of \(4-q+\rho\) (add \(4-q\) entrywise). The Bose multiplicity is that of \(\tau^t\) in \(\mathrm{Sym}^n(\Lambda^q\mathbb C^6)\). This is exterior Cauchy decomposition on the conserved-spinor flag, followed by uniform leg weight and permutation symmetrization. The replay counts monomials directly and Weyl-alternates, independently of the project's character code. [Flag construction](../two-loop-strategy/TWO-LOOP-PROOFS.md#four-dimensional-flag-and-scalar-soft-restriction) · [Independent count](controls.py)

Two quartets sew through an \(SU(8)\) singlet. On a pair pole the quintic can additionally supply a \(70\), fixed by the derivative of the quartet since its cubic has nonzero soft image. Therefore the six-point \(70\) is universal and linear in this derivative. There is no local six-point \(70\) to add. The \(720=[0100010]\) can only be a local polynomial. To obtain its kinematic projection put dual deltas on two flavours, ordinary deltas on the other six, and distribute two \(M_I\)'s and two \(M_{I^c}\)'s symmetrically over the four middle flavours, weighted by \(s_I\) and summed over triples. Here \(M_{ijk}=[ij]\eta_k+[jk]\eta_i+[ki]\eta_j\). Alternation with the fully occupied and empty flavours gives the highest weight of the multiplicity-one \(720\). On the three-plane the two residual covectors are orthogonal, and their squared lengths are \(\epsilon_I s_I\) and \(\epsilon_{I^c}s_I\), where \(\epsilon_I=\prod_{i\in I}\epsilon_i\). The invariant double trace on the symmetric four residual indices is proportional to their product. Its sum is therefore proportional to \(T\), nonzero. The entire \(720\) projection of \(D\) vanishes. This disposes of a soft-visible contact without assigning an unknown value to it.

**Extremal projection.** At six particles the residual metric leg space on the three-plane has dimension two. In an orthogonal basis each of its two rows carries a Clifford spin module for the 16 real flavour directions. The coefficient measured with a coherent vacuum is its pairing with the same pure spinor in both rows. These squares span the highest-weight summand of the symmetric square of the even spin module, \(\Lambda^8_+\mathbb R^{16}\) after complexification. Equivalently the map sends a pure-spinor square to the volume of its eight-dimensional annihilator. This is a projection of a Ward solution and does not assume a dynamical \(SO(16)\) symmetry. In the graviton vacuum the factor stripped from a \(--++++\) read is \(\langle12\rangle^8\). Flipping the four left flavours changes it to \(h\) on the specified read.

Here are coordinates sufficient to reproduce the projection. Write the real sixteen as \(L_8\oplus R_8\). On an orthonormal eight set \(J=\sum_{a=1}^4 e_{2a-1}\wedge e_{2a}\), \(\Omega=\bigwedge_a(e_{2a-1}+i e_{2a})\), \(\Phi=J^2/2+\mathrm{Re}\,\Omega\). The normal \(\mathrm{Spin}(7)\) acts diagonally by the spin representation preserving this Cayley form. In the RR-even self-dual eight-forms its invariant dimensions at left degrees \(0/8,2/6,4\) are \(1,2,4\). Indeed \(\Lambda^2 8=7+21\) and \(\Lambda^4 8=1+7+27+35\). The replay uses the volume sum, two degree-two intertwiners, and the identity, star, Cayley-line and infinitesimal Cayley-orbit pairings at degree four. The four-dimensional graviton complex structure is \((J,J)\) in IIB and \((J,-J)\) in IIA. Flip the first \(J\) to obtain \(S\). For \(Z\) pair each real left coordinate with the corresponding right one. As a four-dimensional scalar this is \(\bigwedge_{a=1}^4(l_a+i r_a)/4\) with unit norm. We take the perturbative real part.

For the eleven-dimensional branch also rotate the circle into a spectator normal. In the \(L,R\) basis the generator has the two equal off-diagonal skew blocks \(J\). In the two normal half-spin representations it has opposite signs. Imposing it reduces the seven-dimensional invariant space to three. The independent real Clifford check builds all seven complementary generators from \(\Phi\), verifies their underlying anticommutators and applies each to the solution space. [Exterior calculation](normal_forms.py) · [All seven normal rotations](controls.py)

**Normalizing the rational map from lower data.** The six-graviton MHV section has neither a double-\(R^4\) residue nor an independent local MHV term. Its normalization is proportional to \(c_g\). In a sphere reference theory, independent left and right normal rotations identify its three-plane stripped value with the extreme NS polynomial. It is consequently a symmetric cubic. To determine the two coefficients from five points, use the positive-graviton soft formula through subsubleading order. For soft leg \(s\) and reference \(r\), each hard leg \(i\ne r\) has factor \([si]\langle ri\rangle^2/(\langle si\rangle\langle rs\rangle^2)\). Shift \(\tilde\lambda_i\) and \(\tilde\lambda_r\) in the five-point amplitude by \(\langle rs\rangle\tilde\lambda_s/\langle ri\rangle\) and \(\langle is\rangle\tilde\lambda_s/\langle ir\rangle\), respectively. No higher-derivative cubic modifies this formula. Use the five-point KLT term \(S_{\rm KLT}M_3^2\) in units of its four-point \(stu\) seed. Along the conserved soft path in the script the constant and linear soft reads, after undoing the little-group weights, distinguish \(O_1,O_2\). Two reference choices give
\[
 F_{\rm MHV}/c_g=14O_1-3O_2/16,\qquad D_{\rm MHV}/c_g=2 .
\]
Direct six-point KLT with the published \(6\times6\) matrix gives the same two coefficients under relabelling and chiral frame reversal. Only the five-point construction is needed for the result. [Soft theorem](https://arxiv.org/abs/1404.4091) · [KLT expansion](https://arxiv.org/abs/1205.1516) · [Authors' disk matrices](https://wwwth.mpp.mpg.de/members/stieberg/mzv/) · [Five-point replay](lower_soft.py)

Independent chiral \(\mathrm{Spin}(7)_L\times\mathrm{Spin}(7)_R\) invariance of the sphere allows only \(x(\mathrm{vol}_L+\mathrm{vol}_R)+y'\Phi_L\wedge\Phi_R\) in this eight-form projection. The MHV read is \(64y'=2\), and the vanishing \(720\) row requires \(x=3y'\). This fixes the sphere normalization \((x,y')=(3,1)/32\). In particular it independently reproduces \(D_Z=5/8\) for the tree descendant. The \(70\) rows pair with \(J_g^2\wedge\mathrm{Re}(v)\), where \(J_g\) is the full four-dimensional graviton complex structure and \(v\) the flavour four-form for a unit scalar. The sphere rows along \(S,Z\) give \(3,3/2\), respectively. Their lower derivatives were \(6,3\). Thus at genus \(g\) the normalized rows are \(r_S=(6-g)/2,\ r_Z=(3-2g)/2\). The conversion is common to the gradient by \(SU(8)\) covariance of the two-derivative sewing.

**Solving the rows.** In the three-dimensional space of eleven-dimensional invariants the \(S\) row is \((0,64,-256)\), \(r_S=(0,96,0)\) as a row vector, and a \(720\) row is \((0,-4,64)\). On its kernel \(D_S=r_S/2\). The classical four-point exponent gives \(r_S=2\), hence \(D_{B_2}/c_2=1\).

In IIB, on the common kernel of the \(720\) rows, the exterior pairings give the following exact row identity, with all entries in units of \(c_g\):
\[
 D_S=\frac{5}{16}D_{\rm MHV}
       +\frac{13}{48}r_S+\frac{31}{96}r_Z+\frac18D_Z .
\]
The script constructs the primitive \((2,2)\) forms, wedges them with \(J_g^2\), and solves the seven-column rational system. With the Green–Wen soft-null coefficient zero, \(D_Z=(5/32)x_Z(x_Z+1)/3\); the conjugate has the same value. This gives \(193/192\) and \(75/128\) for the two particular solutions. A unit shift in both conjugate \(O_2\) coefficients reads \(1/8\) on \(S,S\). Independently, each physical overlap with \(S\) is \(1/4\), so the two conjugate contributions give \(2(1/4)^2\). [Rational reconstruction](ward_read.py)

| Amplitude divided by \(hc_g\) | \(O_1\) coefficient | \(O_2\) coefficient |
|---|---:|---:|
| \(B_2\) | \(20/3\) | \(-1/24\) |
| \(P_2\) | \(20/3\) | \(-7/192\) |
| \(B_3\) | \(4\) | \(-1/40\) |
| \(P_3\) | \(4\) | \(-5/128\) |

### Independent checks

* **Source-sensitive classical check.** The SU(8)-singlet NMHV trace \(N=\langle J_g^4,\text{eight-form}\rangle\) has row \((0,2016,-8064)\) on the eleven-dimensional basis. Thus the projected \(S\) read is \(2N/63\), also before applying \(D\). On the sphere \(N=24F_Z+(33/4)F_{\rm MHV}=(423/2)O_1-(99/64)O_2\) per quartic unit, using the independently computed tree maximal-charge polynomial \(F_Z=4O_1\). Only the singlet \(R^4\)-\(R^4\) sewing changes \(N/c\) when \(\lambda^2/c\) changes. Its NMHV octic on channel \(I\) is the symmetric product of four \(M_I\) and four \(M_{I^c}\), divided by \(P_I^2=-s_I\). Its nine nonvanishing pure-graviton placements reproduce the sewn-quartet numerator \(\langle ab\rangle^4[ef]^4\langle c|P_I|d]^4\). The singlet trace on a residual pure eighth power \(u^8\) is \((105/16)(u^2)^4\). For example a simultaneous four-pair flavour rotation by \(t\) evaluates the unit octic as \(t^4/(1+t^2)^4\), and evaluates \(J_g^4\) as \(24(4it)^4/(1+t^2)^4\); \(\|J_g^4\|^2=24^2\binom84\) fixes this factor. Orthogonality gives a further \(\binom42/\binom84=3/35\). Summing ten unordered channels gives \(N_{R^4R^4}=-9T/32\). The sphere has \(\lambda^2/c=2\) from the square of the gamma-function logarithm. Moving it to \(10/3\) and multiplying by \(2/63\) recovers the complete \(B_2\) polynomial in the table. Conversely its double-soft read selects \(10/3\) without using the released regular row. [Independent quartic sewing, eqs. (6)–(8)](https://arxiv.org/abs/1009.1643)
* **Poles and soft limits.** All 15 pair and ten independent triple channels pass the full state-sum selection test. Both scalar soft legs give the stated descendant. Each soft graviton leg supplies two soft momenta through \(h\), as required since the lower component has an inadmissible flavour spread. The replay takes each single-soft face with explicit on-shell recoil, checks the five-point cubic, and tests the double-soft box reduction. It also recovers the genus-zero full NS sphere amplitude from the IIB reconstruction.
* **Gauge and frame.** The circle numerator was recomputed as a Lorentz trace \(t_8(F_1F_2F_3F_4)\) using reference spinors on legs 5 and 6 in separate evaluations. It gives \(\langle12\rangle^2[34]^2\) in both gauges. An independent little-group rescaling of all six legs changes the amplitude by \(20736/1500625\), precisely the external helicity weight. The resulting unordered circle answer agrees with the original ordered-simplex answer after this frame conversion. The five-point MHV reconstruction independently uses soft references 1 and 4. [Gauge, worldline and soft controls](controls.py)

## T3. Interpretation

The residual polynomials are \(-hc_2 O_2/192\) and \(9hc_3 O_2/640\). Their ratio is \(-\pi^2/105\). Both matches would require the common coefficient \((B_g-P_g)/(hO_2d_g)=3/131072\) on this NS state. For the pure \(ZZ\) read, with a unit \(hO_2\) vertex and its conjugate included on the NS side, the required coefficient is \(3/16384\) multiplying \(d_g\). These numbers specify the value the remaining independent string measurement must find in the conventions of this report. Translating to a bare modular-function constant also requires fixing the operator normalization used with it.

The pass verifies a necessary condition on the two lower identifications. One direct genus-one maximal-charge normalization would distinguish simultaneous agreement from a common displacement along the remaining direction. A failure, with the external states and matching fixed, would exclude the joint genus-two/genus-three identification or the IIB modular comparison. A single linear combination could not by itself locate the error. The result supports the lower-amplitude step of the compactification argument. It leaves open the compactified quantum-source comparison, a lift of a ten-plane primitive to eleven dimensions, and cancellation of the full two-loop obstruction. [Audit, six-particle pilot and falsification table](../audit-two-loop-strategy/AUDIT-two-loop-strategy.md)

## Replay and provenance

From this directory run the following with Python 3.12 (tested with 3.12.14). The replay uses the standard library, assertions enabled, no network and one process. It verifies the pinned inputs before recomputing the amplitudes.

```powershell
python -B replay.py
```

The final JSON contains `"verdict": "pass"` and `"test_over_pi6": "0"`. [Recorded numerical receipt](exact-results.json) · [SHA-256 of calculation and project inputs](input-hashes.json) · [Primary-source URLs, byte counts and SHA-256](source-hashes.json)

The native classical archive is opened read-only at its release path. The disk matrices and archived literature are in this directory. All new scripts, records and handoffs are local to the six-particle-check folder.
