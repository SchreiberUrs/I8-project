**Verdict (a). The independent IIB value is \(3/16384\)** multiplying \(d_g\) for a unit pure-\(ZZ\) vertex \(hO_2\). The genus-one string amplitude gives \(3\zeta(2)\zeta(3)/16384\) as the coefficient of \(hO_2\). A genus-two worldsheet check gives the same normalization. The corresponding coefficient on the specified NS–NS state is \(3/131072\) multiplying \(d_g\). Together with the recorded six-particle PASS, this confirms both lower identifications on that state.

# Independent normalization of the six-particle IIB contact

## F1. The measured amplitude

Take a unit circular vector \(e=(u+iv)/\sqrt2\) in a spectator two-plane. I measured the ten-dimensional torus amplitude with four gravitons \(1^-,2^-,3^+,4^+\) and two identical internal NS–NS states \(X=e_L\otimes\bar e_R\). All external momenta lie in the original three-plane. This gives an ordinary nonzero component of the genus-one string correlator. The relation to the maximal-charge \(ZZ\) component has nonzero slope. There is also a component of the same correlator in the normal-rotation representation \(\mathbf{35}_L\otimes\mathbf{35}_R\) whose *zero* provides a second measurement.

Use \(h=\langle12\rangle^4[34]^4,\ s_{ij}=\langle ij\rangle[ij]\), \(A=\sum_{i<j}s_{ij}^3\), and \(T=\sum_{i<j<k}s_{ijk}^3\), counting all twenty triples. The unit operators are \(O_1=(10A+3T)/32\) and \(O_2=2A-T\). Remove the momentum delta function, common phase, \((\kappa/2)^{n-2}\), the common dimensionful factor, and the genus power \(y^{3-2g}\), \(y=\operatorname{Im}\tau_{\rm IIB}\). Fix the quartic unit \(c_g\) by \(M_4^{\rm EH}=h/(stu)\) and \(M_4^{(14)}=hc_gstu\). For either extreme scalar component write \(M_{VV,g}^{(14)}=hc_g(a_VO_1+b_VO_2)\). T3 asks for \(N=c_g b_Z/d_g\), with \(d_1=\zeta(2)\zeta(3)\). This fixes the normalization of the *matrix element*, including the normalization of the operator accompanying the modular form. [Green–Wen, eqs. (3.24)–(3.26), (3.33)](https://arxiv.org/html/1904.13394)

The two genus-one measurements and their sensitivity to a freely varied \(b_Z\) are

| String observable, per quartic unit | Worldsheet value | Value with \(b_Z\) free |
|---|---:|---:|
| \(D_X=b_X+5a_X/32\), two internal \(X\)'s | \(1/6\) | \(55/384+b_Z/8\) |
| \(m_{35}\), normalized exterior-tensor projection defined below | \(0\) | \(3/2048-b_Z/128\) |

Either equation gives \(b_Z=3/16\). The soft-visible coefficient is \(a_Z=2/3\), so the full torus maximal-charge component in these units is
\[
 M_{ZZ,1}^{(14)}=hc_1\left(\frac23O_1+\frac3{16}O_2\right).
\]
On the brief's spinors the polynomial in parentheses is \(121277898\). The calculation uses the string sphere to normalize the lower Ward data, the torus correlator to measure the six-point contact, and string moduli integrals to measure the quartics. The earlier branch and circle amplitudes enter only in interpreting the answer against the recorded PASS.

## F2. Computation

### 1. Evaluate the nonzero torus component

At fixed worldsheet loop momentum \(\ell\), each of the two left \(e\)'s can contract only with \(\ell\). They are null, orthogonal to every external momentum and orthogonal to every graviton polarization. The chiral epsilon term also vanishes, since all available vectors span fewer than ten dimensions. In zero-picture NS vertices both scalar insertions must therefore use their bosonic derivatives. The four graviton insertions saturate the chiral spin sum and give the ordinary position-independent four-field tensor. The conjugate block supplies two \(\bar e\)'s. Equivalently, these are the two loop-momentum slots of the six-point chiral correlator. The Gaussian average of \((e\cdot\ell)^2(\bar e\cdot\ell)^2\) has two cross-pairings and scales as \(\tau_2^{-2}\). The two extra insertion areas supply \(\tau_2^2\). The result, after extracting \(h\), is the six-insertion scalar Koba–Nielsen integral with uniform, unit-area insertion measures. Here \(\tau_2\) refers to the worldsheet. [Mafra–Schlotterer, six-point chiral correlator, §3.3](https://arxiv.org/pdf/1812.10971v2) · [Torus six-point left–right contractions, eqs. (4.9)–(4.11)](https://arxiv.org/pdf/1603.04790v2)

For the absolute external-state factor, take both scalar momenta soft. Use the spectator two-plane Kähler coordinate \(t=B_{uv}+iA_t\), \(A_t=\sqrt{\det G}\). The polarization \(e\otimes\bar e=(\delta_{ij}-i\epsilon_{ij})/2\) changes the area and \(B\) in a unit complex combination. At \(G=A_t{\bf1}\) the reduced NS kinetic form \(\operatorname{tr}[(G^{-1}dG)^2-(G^{-1}dB)^2]/4\) is \(dt\,d\bar t/(2A_t^2)\). With the Einstein prefactor \(2/\kappa^2\), the canonical complex fluctuation on the unit disk is \(2z/\kappa\). Along its holomorphic axis \(A_t/A_{t,0}=(1-z)^{-1}\). For the ten-dimensional genus-\(g\) term the four-dimensional coefficient is \(Y^{6-g}V^g\), \(Y=e^{-2\phi_4}\), \(V\) the string-frame spectator volume. Indeed the string prefactor is \(V e^{(2g-2)\phi_{10}}=V^gY^{1-g}\), and the metric conversion of a fourteen-derivative term gives \(Y^5\). Holding \(Y\) and the other metric moduli fixed, the two labelled \(X\) soft insertions at \(g=1\) give \(\partial_z^2(1-z)^{-1}|_0=2\). The spectator moduli here specify the external states of the uncompactified local term. [Background soft derivatives](https://arxiv.org/pdf/1505.05861v2)

Normalize the torus Green function to have zero insertion average. At cubic order in the scalar exponential, a graph with a degree-one vertex integrates to zero. Three parallel edges contribute \(D_3\,A/6\), with the \(1/3!\) from the exponential. A triangle contributes \(E_3\sum_{i<j<k}s_{ij}s_{jk}s_{ki}\). In the lattice normalization for this Green function \(D_3=E_3+\zeta(3)\). The finite analytic modular integral of \(E_3\) vanishes. Its Laplace eigenvalue is 6 and the cusp boundary derivative has only nonconstant powers of the cutoff. With the same analytic extraction at four and six points, only \(A\zeta(3)/6\) survives. At four points \(A=6stu\). Restoring the two-soft normalization therefore gives
\[
 \frac{M_{XX,1}^{(14)}}{hc_1}=\frac A3
   =\frac23O_1+\frac1{16}O_2,\qquad D_X=\frac16 .
\]
The finite-part extraction here has no fourteen-derivative massless threshold ambiguity in ten dimensions. A one-loop massless threshold at this order would require four derivatives beyond the two-derivative vertices, below the first string correction. The replay enumerates all cubic labelled-edge multisets and extracts these coefficients on two conserved on-shell points. The modular graph identity is an analytic input. [D’Hoker–Green–Vanhove, eqs. (3.10)–(3.12)](https://arxiv.org/pdf/1502.06698v2) · [Ten-dimensional analytic torus integral, eqs. (2.9)–(2.12)](https://arxiv.org/pdf/1405.6226v2)

### 2. Convert to a unit pure-\(ZZ\) vertex

Here is the linear conversion, including the lower data used in it. On the three-plane the two residual leg directions in the six-wave supersymmetry solution carry spin modules of the real sixteen \(L_8\oplus R_8\). The square of a coherent even spinor projects onto the self-dual eight-form given by its annihilator volume. This projection commutes with independent rotations of the chiral spin eights. Taking the same linear combination of evaluations at two momentum points defines \(D(aO_1+bO_2)=b+5a/32\) on each extreme component and extends linearly to the Ward tensor. In particular it kills \(T=4O_1-5O_2/8\).

For clarity, the lower-data conditions used in this conversion are the string-side Ward reduction of the six-particle check. A four-point sewing is an \(SU(8)\) singlet. Five points can also supply a \(\mathbf{70}\), whose soft image fixes it from the gradient of the quartic. The local six-point fourteen-derivative multiplicities are \([0200000]+[0000020]+2[0002000]+[0100010]\). Thus there is no additional local \(\mathbf{70}\) or six-graviton MHV singlet. Two sewn \(R^4\)'s have Grassmann degree 24 and drop out of the MHV read. The \([0100010]=\mathbf{720}\) has no pole source. Its one local copy has three-plane double trace proportional to \(T\): in a triple channel its two residual covectors \(M_I,M_{I^c}\) have disjoint support and squared norms \(\epsilon_I s_I,\epsilon_{I^c}s_I\), where \(\tilde\lambda_i=\epsilon_i\lambda_i\). Tracing their symmetrized product with two copies of each, and multiplying by the channel weight \(s_I\), gives a common multiple of \(s_I^3\). The replay checks the channel norms by determinants. It also recomputes the local spectrum: for the conserved-spinor flag partition \(\tau=(6,6,\rho,0,0)\) of size \(nq\), it counts the multiplicity of its transpose in \(\mathrm{Sym}^n(\Lambda^q\mathbb C^6)\) by Weyl alternation and transposes the residual partition \(4-q+\rho\) to obtain the flavour weight. At five points only \([0001000]\) survives. [Ward spectrum and trace derivation, T2](SIX-PARTICLE-CHECK.md) · [Local spectrum and trace replay](followup/local_ward.py)

For the sphere calibration the replay evaluates \(A_{\rm PT}^{\,t}S_{\rm KLT}M_3^2 A_{\rm PT}\), with opposite endpoint orderings in the two Parke–Taylor vectors. Squaring the cubic term in the closed-string gamma-function logarithm gives \(2\zeta(3)^2(\alpha'/4)^6\) in the four-point \(stu\) unit, so the normalized sphere insertion is precisely \(M_3^2\). The two six-graviton evaluations are \(3729429864\) and \(58925144958696\) after stripping \(\langle12\rangle^8\). They give \(14O_1-3O_2/16\), hence \(D_{\rm MHV}=2\) per quartic unit at every genus. The replay reverses the chiral frame and permutes the labels at each point. [Schlotterer–Stieberger, closed-string expansion](https://arxiv.org/pdf/1205.1516v3) · [Published six-point disk matrices](https://wwwth.mpp.mpg.de/members/stieberg/mzv/matrices/6ptP2P6)

Use the RR-even diagonal-\(\mathrm{Spin}(7)\) invariant basis in this order: the sum of the two chiral volumes, the identity and the Cayley contraction on \(\Lambda^2 8\) paired with its dual, then the identity, star, Cayley-line pairing and infinitesimal Cayley-orbit pairing on \(\Lambda^4 8\). On each spin eight use \(J=e_{12}+e_{34}+e_{56}+e_{78}\), \(\Phi=J^2/2+\operatorname{Re}\bigwedge_j(e_{2j-1}+i e_{2j})\). The replay wedges and pairs the actual forms to produce the following rows. The three primitive tests are \(J_4^2\) times primitive \((2,2)\) forms in the four-dimensional complex flavour structure \(J_4=(J,J)\).

| Row | Coefficients in this basis | Value |
|---|---|---:|
| Graviton MHV | \(0,0,0,0,0,64,-256\) | \(2\) |
| \(\mathbf{70}\) along \(S\) | \(0,0,0,0,0,96,0\) | \((6-g)/2\) |
| \(\mathbf{70}\) along \(Z\) | \(0,0,-48,0,0,48,384\) | \((3-2g)/2\) |
| Primitive 1 | \(0,4,-4,-4,4,0,0\) | \(0\) |
| Primitive 2 | \(4,0,8,0,-4,-12,0\) | \(0\) |
| Primitive 3 | \(0,16,16,16,16,0,256\) | \(0\) |
| Two \(X\)'s | \(0,0,0,16,16,0,0\) | measured \(1/6\) at genus one |
| Two \(Z\)'s | \(2,-56,0,0,70,14,224\) | sought |

The sphere has independent left and right normal rotations, so only the volume and Cayley-line columns survive. The MHV and primitive rows then give \(3/32,1/32\) in those columns. Pairing with the two \(\mathbf{70}\) rows gives \(3,3/2\) on the sphere. Their sources are first derivatives. The NS dilaton exponent changes from 6 to \(6-g\) and the ten-dimensional Einstein-frame IIB axiodilaton exponent from 3 to \(3-2g\), giving the entries in the table. For the \(ZZ\) descendant, double differentiation of \(y^{x}\) in the unit disk gives \(x(x+1)\). Since \(O_1\) reduces to \(3stu\) in the double-soft limit, \(a_Z=x(x+1)/3\), \(x=3-2g\). This fixes the descendant without a six-point contact input.

In the four-dimensional flavour basis the chiral vector six is \(\Lambda^2{\bf4}\). Choose \(e\) in slots \(1,2\) on the left and its conjugate in slots \(3,4\) on the right. Flipping those four complex structures gives the \(XX\) row. For \(ZZ\) use the real part of \(\bigwedge_{j=1}^8(e_j+i e_{j+8})\); the associated unit four-dimensional scalar is \(\bigwedge_{a=1}^4(l_a+i r_a)/4\). Together the first seven rows are invertible. Solving the first six with \(D_Z=5a_Z/32+b_Z\) free gives \(D_X=55/384+b_Z/8\) at genus one. Substitution of the measured \(1/6\) yields \(b_Z=3/16\). The same unit change of \(b_Z\) projects to \(1/8\) on the original pair of NS scalars, including the conjugate contact. [Exterior algebra implementation](normal_forms.py) · [Follow-up row construction and solve](replay_followup.py)

### 3. Independent zero-channel and genus-two checks

The torus six-point correlator is a sum of left–right scalar products, vector contractions, and a symmetric two-tensor contraction. This includes the scalar pseudo-invariant terms. Restrict a chiral ten-vector to momenta in a three-plane. The only normal representations that can be exchanged in these products are \(1,7,27\): the two normal slots belong to \(\operatorname{Sym}^2 7=1+27\). Hence the channel \(\Lambda^3 7=\mathbf{35}\) is absent at the level of the full correlator. The argument applies through insertion collisions and to each coefficient of its analytic expansion. Equivariance suffices here: the supersymmetry solution space is stable under the compact chiral normal groups. Its orthogonal projector and the coherent-state map intertwine them, so projecting the integrated wave tensor cannot create a missing representation. [Mafra–Schlotterer, eqs. (4.9)–(4.11)](https://arxiv.org/pdf/1603.04790v2)

In \(\Lambda^4 8\) this \(\mathbf{35}\) is the anti-self-dual space. Put \(v=e_{1234}-*e_{1234}\); pairing with \(v_L\otimes v_R/\|v\|^2\) reads \(m_{35}=(0,0,0,1,-1,0,0)\). Following the first six rows of the table with \(m_{35}\), the linear combination of these seven rows equal to the \(ZZ\) row has coefficients
\[
 \left(11/2,-29/6,11/4,-23,1/2,9/4,-128\right).
\]
This gives \(D_Z=5/8-g/3-128m_{35}\) wherever the stated lower rows apply. At \(g=1\), the worldsheet zero gives \(D_Z=7/24\), reproducing \(b_Z=3/16\) without using the \(XX\) measurement. The separate \(\mathbf{21}\) torus projection with \(v=e_{12}-e_{34}\) gives the same answer. The primitive rows relate these two zeros, so they count as one constraint on the remaining coefficient.

At genus two, chiral splitting keeps two loop momenta fixed. Only their two normal vectors can correlate rotations of the two chiral blocks. Their common stabilizer contains \(\mathrm{Spin}(5)\) on each side separately. There is no invariant three-form in \(\Lambda^3(\mathbb R^2\oplus\mathbb R^5)\) under \(SO(5)\), so \(m_{35}=0\) also at genus two. This uses the general fixed-period splitting formula; no explicit genus-two six-point integrand is needed. An independent rational Lie-algebra computation in the spin eight gives fixed dimensions \((0,0)\) on \((\mathbf{21},\mathbf{35})\) for one normal and \((1,0)\) for two. Three independent normals *can* make a three-form. The zero is used only through genus two. [Chiral splitting, §§2.2–2.3 and eqs. (2.15)–(2.19)](https://arxiv.org/pdf/2006.05270v2) · [Spin-representation stabilizer calculation](followup/stabilizers.py)

| Genus | \(D_Z\) | \(a_Z\) | \(b_Z\) |
|---:|---:|---:|---:|
| 0 | \(5/8\) | \(4\) | \(0\) |
| 1 | \(7/24\) | \(2/3\) | \(3/16\) |
| 2 | \(-1/24\) | \(0\) | \(-1/24\) |

The sphere yields the published tree maximal-charge shape, proportional to \(O_1\). At genus two the descendant itself vanishes, so this independent genus isolates the soft-null contact directly. [Tree amplitude, Green–Wen §4.4](https://arxiv.org/html/1904.13394)

### 4. Absolute string normalization and comparison

In the four-point sphere-residue convention, use \(\hat s=\alpha's/4\), and similarly for \(t,u\). The residue \(1/(\hat s\hat t\hat u)\) supplies the first \(4^{-3}\) when converting a constant analytic string term into the \(h\) convention. A cubic term supplies another \(4^{-3}\) after the common dimensionful factor has been stripped. At genus one the string measure for the leading integral is \(\pi\,d\mu_1\), with \(\int d\mu_1=2\pi/3\). This gives \(4\zeta(2)\). At cubic order the four-point graph relative to this leading term is \(\hat s\hat t\hat u(D_3+4E_3)\), whose finite integral leaves \(\hat s\hat t\hat u\zeta(3)\) times the volume. Hence
\[
 c_1=\frac{4\zeta(2)\zeta(3)}{4^6},\qquad
 N=\frac{c_1(3/16)}{\zeta(2)\zeta(3)}=\frac{3}{16384}.
\]
The measure can also be read by integrating the usual hyperbolic area with \(d\mu_1=2\,dx\,dy/y^2\). [D’Hoker–Green–Pioline–Russo, eqs. (2.9)–(2.14), (5.19)](https://arxiv.org/pdf/1405.6226v2)

For the second genus the separating divisor gives \(\int_{\mathcal M_2}\varphi\,d\mu_2=(2/5)(1/4)(2\pi/3)^2\pi=2\pi^3/45\). The factors are the Laplace boundary prefactor, the divisor quotient, the two torus volumes and the normal flux. The genus-two string coefficient is \(\pi\int\varphi\), multiplying \(\hat s^3+\hat t^3+\hat u^3=3\hat s\hat t\hat u\). Thus \(c_2=24\zeta(2)^2/(5\cdot4^6)\). This uses the worldsheet evaluation of the period. [D’Hoker–Green–Pioline–Russo, eqs. (2.23), (5.16)–(5.21)](https://arxiv.org/pdf/1405.6226v2)

For comparison across genera, subtract half the constant mode of \(E_0E_1\) from that of \(\mathcal E^{(3)}_1\) in Green–Wen's lowering equation. On \(y^x\), divide by \((x-2)/2\) and normalize the genus-one term to \(\zeta(2)\zeta(3)\). This gives \(d_0=0,\ d_2=-4\zeta(2)^2/15,\ d_3=\zeta(6)/15\). The genus-two result independently yields \(c_2(-1/24)/d_2=3/16384\). Only at this comparison step is the ratio of modular modes used. On the project's NS state the common coefficient is \(N/8=3/131072\), exactly the value required by the recorded residuals. This settles the two lower-amplitude matches on that state. Cancellation of the full eleven-dimensional two-loop obstruction remains a separate question. [Green–Wen, eqs. (3.27)–(3.33)](https://arxiv.org/html/1904.13394) · [Recorded six-particle result, T3](SIX-PARTICLE-CHECK.md#t3-interpretation)

## Replay and provenance

From the six-particle-check directory, run Python 3.12 with assertions enabled. The default invocation recomputes the result. The following invocation also compares every output with the saved receipt.

~~~powershell
python -B replay_followup.py --verify-receipt
~~~

The replay is serial and offline. It verifies the SHA-256 and size of each input before importing the exterior algebra and running the calculation. The receipt contains the two on-shell evaluations for each polynomial, the Ward matrix and its dual certificate, the stabilizer dimensions, and both absolute measurements. The analytic inputs are the cited chiral correlators, modular graph identity, worldsheet measures and soft/Ward identities. The code performs the tensor contractions, graph combinatorics, period-factor conversions and rational solves. [Input hashes and primary-source URLs](followup/inputs.json) · [Exact result receipt](followup/result.json) · [Six-insertion graph replay](followup/torus_component.py) · [Sphere replay](followup/sphere_calibration.py)
