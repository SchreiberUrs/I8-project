# The pure three-form quartic contact and its first metric variation

Use the flat oriented frame of the classical action. Write \(F_i=k_i\wedge C_i\), with no Fourier \(i\) in a derivative. For arbitrary four-form polarizations \(f,g\), define the Lorentz scalar \((f,g)=\sum_{|A|=4}\eta_A f_A g_A\), and similarly for three-forms. Let
\[
 S_{ab}(f,g)=\eta_a[(\iota_a f,\iota_b g)+(\iota_a g,\iota_b f)]-\delta_{ab}(f,g),
 \qquad T_I(f,g)=\operatorname{sgn}(I,I^c)(f\wedge g)_{I^c}.
\]
Here \(S_{ab}\) is the coordinate density conjugate to \(e_a{}^b\) in the flat frame, and \(T_I\) the density conjugate to the ordered \(C_I\). Both are full *polarized* pair currents. They follow from \(-e F_{abcd}F^{abcd}/48\) and \(CFF/6\). The latter gives \(FF/2\) upon variation, with its factor of two restored on two distinct waves. The test compares all entries in both currents on 24 physical pairs with direct evaluation of the full classical source.

Given a second current \((U,V)\), put
\[
 N(S,T;U,V)=\tfrac12\sum_{ab}U_{ab}
       \big[-\eta_a\eta_b S_{ab}+\delta_{ab}\operatorname{tr}(S)/9\big]
             -\sum_I\eta_I T_I V_I .
\]
These are the two nonzero classical channel numerators for four external three-forms. The trace subtraction comes from the eleven-dimensional de Donder propagator expressed in frame perturbations. The three-form inverse acts with the second displayed sign. The bare classical action has no local contact on four pure three-forms. Write \(N_{ij|lm}\) for the displayed contraction on those slots, \(d_{ij}=2k_i\cdot k_j\), and \(b=\lambda/t_{\mathrm{classical}}\). An off-shell polynomial extending the complete polarized four-form amplitude at orders \(r=1,2\) is
\[
 V_r=\frac{a_r b^r}{8}\sum_{(i,j,l,m)\in S_4}
      d_{ij}^{\,r-1}(d_{il}d_{im})^{r}\,N_{ij|lm},\qquad
 a_1=1,\quad a_2=3/10 .
\]
On conserved massless inputs the factor is \((stu)^r/s_{ij}\) wherever the denominator is nonzero. The polynomial defines the cleared expression on the channel divisor. The eight label orders per unordered partition explain the denominator. The quartic density on four identical arguments is \(V_r/4!\). Replacing each contracted momentum by an ordinary derivative on its own flux slot gives the finite jet representative. The symbol contains ten additional derivatives at order two and uses only \(F\), so it also gives a strictly potential-independent contact off shell. The summand is invariant under the proper Lorentz group. Spinor tests enter the separate complete-multiplet four-wave packet.

In this chosen four-field representative, negative variation with respect to the independent flux gives a cubic seven-form. Give the test slot momentum \(k_4=-k_1-k_2-k_3\) to perform every integration by parts. With \(e_A\) the unit four-form on ordered \(A\),
\[
 (H_{7,(3)}^{(r)})_{A^c}
  =-\operatorname{sgn}(A,A^c)V_r(F_1,F_2,F_3,e_A).
\]
This formula accepts arbitrary momenta and arbitrary fluxes. Polarization or polynomial interpolation supplies arbitrary finite Taylor coefficients. The potential Euler contribution is the three-index density dual to \(-dH_{7,(3)}^{(r)}\). On three independent off-shell fluxes the test compares each of its 165 coordinates with a fourth potential variation of the original polynomial. On the on-shell fixture the two terms of \(V_2\) are \(-384/5,-576/5\). They give \([F_4\wedge H]_{\rm top}=192\) at \(b=1\).

A constant frame \(e\) sends the momenta and fluxes into tangent indices by \(e^{-1}\), and multiplies the density by \(\det e\). For \(e=1+xh\) the operations at \(x^1\) are \(\operatorname{tr}h\), one insertion of \(-h\) on each covector index of the momenta and fluxes, and the product rule on the displayed polynomial. This computes the five-field density component with four forms and one constant frame perturbation. It also gives the corresponding four-field flux response. All connection and curvature terms containing derivatives of this frame vanish on the constant-frame test. With \(h_3{}^3=1,h_9{}^9=-1\) the five-field density reads \(384\) and the current paired with \(F_4\) reads \(-384\). An independent exact fifteen-node interpolation of a nonconstant-in-\(x\) shear returns \(-1152\) for a second density variation. A constant Lorentz rotation gives zero.

**Representative and scope.** The physical four-point amplitude and its pairing with an on-shell fourth state are fixed in the agreed lower-field sector. This formula chooses a local off-shell extension on the flat pure-form subspace and its constant-frame orbit. Differences of off-shell extensions can contribute Euler terms or improvements to the current. The complete spectral/Noether representative also has curvature, fermionic and differentiated-frame terms. Transport to its particular off-shell coefficients requires solving its representative comparison. The soft-frame calculation evaluates a local density coefficient and does not include five-point exchange diagrams.

**Replay.** In the extraction with Python 3.12 and python-flint 0.9 run the following commands. The example uses three physical flux waves and two specified four-form test coordinates. Remove that selection to compute all 330 current coordinates and the full cubic Euler density.
~~~text
python -B verify_flux_contact.py
python -B read_flux_contact.py three-flux-input.json
~~~
