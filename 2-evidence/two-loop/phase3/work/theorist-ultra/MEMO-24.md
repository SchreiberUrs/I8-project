# Memo 24. The two-flux Ward identity and the full two-form-source action corner

20 November 2026. A two-flux contact on the marked path from Memo 23 depends only on the ordinary quadratic background Einstein and form sources. This gives a smaller exact representation of the remaining quantum contraction. For the same fixture and partition, including both allowed action cubics with three-form fluctuations in the two right slots, I get
\[
                   -165693516539/28443289190400 .
\]
The spin ghost is inserted on the all-form line. The charged gravitino runs on its companion. The result is in the stripped field, BV and Fourier units of Memo 23; it does not include other right field species or the other allocations of the ghost and matter.

## A local identity for an arbitrary pair

Let \(F,G\) be two on-shell external fluxes with transfers \(h_F,h_G\). Let \(K\) be the incoming momentum of the bosonic fluctuation and \(L=K-h_F-h_G\) its outgoing momentum after the pair. Define
\[
 S_F(H)=H\cdot F-\tfrac12\mathrm{tr}H\,F,\quad
 V(F,C)^i=\langle\iota_{i^*}F,C\rangle,\quad
 J^{ij}(F,G)=\langle\iota_{(i^*}F,\iota_{j^*)}G\rangle-\tfrac12g^{ij}\langle F,G\rangle .
\]
Here \(\cdot\) is the degree-preserving action of an endomorphism on exterior tensors. The trace-reversed stress is \(P J=2(J-g\,\mathrm{tr}J/9)\). There is one contribution when the stress divergence in the bare ghost mark removes the denominator between \(F,G\), a second from their swapped order, and a third from the \(HHFF\) Hessian. The latter has the relative minus required by the inverse Hessian expansion. All three have exactly the same six-point list after removing the middle denominator. In the combined source let \(D\) denote the vector still multiplied by \(\slashed L\gamma(D)\Omega/4\).

For an incoming metric fluctuation one has, even at nonnull \(K,L\),
\[
 \begin{split}
 D_H={}&-V(F,\iota_{K-h_G}S_G(H))-V(G,\iota_{K-h_F}S_F(H))-2J'(H;F,G)L\\
     ={}&2H(JK)-K(H:J).
 \end{split}
\]
To prove this, vary the diffeomorphism identity for the weight-one stress density \(\sqrt{g}\,J^{ij}\). Its divergence, plus \(\Gamma^i{}_{jk}\sqrt g J^{jk}\), is half the sum of the two Maxwell divergences contracted into the other flux. The external Maxwell equations remove the terms varying the outside contractions. The varied inner divergence is \(\iota_{K-h_G} S_G(H)\) and its exchanged counterpart. The variation of \(2\Gamma^i{}_{jk}J^{jk}\), with \(\partial H=-K H\), gives \(-2H(JK)+K(H:J)\). The density derivative gives \(-2J'L\), proving the formula with the displayed signs. It can also be verified by twice varying \(-\sqrt g\langle F,G\rangle_g\).

For incoming \(C\), the two terms before combination are minus the two \(V\)'s formed with the Chern–Simons outputs. Since \(\langle A,C_{\rm out}\rangle=[A\wedge G\wedge K\wedge C]_{\rm vol}\), the combined source is
\[
 D_C^i=-[\iota_{i^*}(F\wedge G)\wedge K\wedge C]_{\rm vol}.
\]
Consequently a pair with \(J(F,G)=0,\ F\wedge G=0\) drops out identically for all incoming fields and momenta. All neutral-neutral pairs of A12 satisfy both equations. The two background tensors here are precisely the ordinary quadratic Euler sources that enter the classical tree returns. This identity does not by itself prescribe their matched lower correction.

## Further reduction at the strict upper centre

For a neutral flux and the all-upper charged flux, \(J\in\mathrm{Sym}^2 L_5\), while \(W=F\wedge G\) contains all five upper directions if it is nonzero. On the affine cut \(K=K_0+qn,\ L=L_0+qn\), one has \(JK=0\) and \(\slashed L\slashed K\Omega=O(q^2)\). The entire metric input therefore drops out through first order. For the form input use the vanishing twelve-form \(W\wedge K\wedge C\) to move the interior contraction to \(K\wedge C\). The part in the direction \(K\) drops out by the same slash identity. In the other part \(W\wedge K=qW\wedge n\). The complete fused-pair coefficient is just
\[
 [q]\ \slashed L\gamma(D_C)\Omega/4
             =-\tfrac12[W\wedge n\wedge\iota_{L_0}C]_{\rm vol}\,\Omega .
\]
It has zero constant. Every external neutral or upper flux kills \(\Omega\) by its Clifford action. Thus no spin-prefix vertex can precede this pair. The formula proves the cancellations between the divergence and the \(HHFF\) contact at \(d=1,2\) in Memo 23 for every such external polarization, with arbitrary incoming field and subsequent source marking.

The other term uses one marked flux \(F\) from \(R\) to \(L\) and has six **distinct labelled nodes**, before any accidental kinematic coincidences. After subtracting the joint rigid/flux contact it is
\[
 12 E_\Omega(F;H,C)=\{\gamma(\iota_L S_F(H))+\slashed L\gamma(S_F(H))
        +\gamma(*(F\wedge R\wedge C))+\langle F,R\wedge C\rangle\}\Omega .
\]
Here the star is fixed by \(\langle A,*Z\rangle=[A\wedge Z]_{\rm vol}\) for the three-form test \(A\). This follows from the two pinched terms, \(\chi\delta_HT(F)=-\gamma(S_F(H))/12\), and the ordinary trace \(\mathrm{tr}H_{\rm out}=-2\langle F,R\wedge C\rangle/3\). Only \(d=0,1,2\) neutral spin-prefix lengths can survive. No tangent Wick pair remains in this representation. As a check, this one-flux term and the rank-one pair term reproduce the whole table of Memo 23 after adding their respective columns.

## Both action cubics at the two three-form slots

For two right three-forms the possible ordinary action corners are \(CCC\) and \(HCC\). In the latter,
\[
  \delta_\eta H^{ij}=\tfrac14\sum_v(e_v^i G_1(\eta,\psi^v)^j+e_v^j G_1(\eta,\psi^v)^i),\qquad
  S_{HCC}(\delta H,f,g)=\langle f,S_g(\delta H)\rangle .
\]
Integrate line B first. For each spin mask its two cubics yield fixed four-forms \(U\) for line A to read by \(\iota_{p_R}U\). Thus all the reductions derived with a transverse right form apply unchanged. The two right derivatives have the same \(+p_R\) convention in both sectors. In the signed coupled action \(S_{CCC}\) is minus the unit volume of Memo 23: inserting the incoming fluctuation derivative \(-R\) into this cubic produces the ordinary *positive* \(C\)-to-\(C\) volume step above. The kinetic \(HCC\) cubic has the displayed positive stress normalization. This ties their relative sign using two vertices of the same action.

| Spin-prefix length \(d\) | Unit CS, one flux | Unit CS, fused pair | Stress, one flux | Stress, fused pair |
|---:|---:|---:|---:|---:|
| 0 | \(123582532849/47405481984000\) | \(-84101/387072000\) | \(-13599204001/3950456832000\) | \(7649771/146313216000\) |
| 1 | \(6700294117/71108222976000\) | 0 | \(3506937227/71108222976000\) | 0 |
| 2 | \(117709/237027409920\) | 0 | \(-56107/296284262400\) | 0 |

The stress sum is \(-47514882353/14221644595200\). Subtracting the unit CS sum gives the combined signed number above. The overall ghost-inverse sign, source convention, statistics/Wick multiplicities and normal-separation weight are still stripped. Each A row uses all its orderings; every companion read includes all 120 mixed orders from Memo 21.

Two additional selection rules extend to other allocations with the same right form strengths and rigid mark on a pure-form line. If that line has four matter waves plus the mark, the other has six matter waves. The marked line then starts at six denominators, and its exact inverse-shell factors reduce it below six; it vanishes on the strict centre. The shorter joint-contact line vanishes as well. If all five forms on the marked line are neutral, the boost scaling \(e_4,f_4\) oppositely fixes its shifts and the normal. Its five external fluxes have net weight \(-5\), the rigid spinor \(+1/2\). Its output spinor and right four-form marking together can carry absolute weight at most \(3/2\). The integral is equivariant under this boost and is zero. These exclusions require the indicated endpoints and leave the separated four-neutral-plus-one-charged configuration.

## Checks

double_flux_ward.py compares the reduced pair vector to the two ordered flux currents and the full quartic stress Hessian for all 231 bosonic basis fields, on six pairs at off-shell momentum. The 1,386 exact comparisons pass. hard_cs_reduced.py --full independently rebuilds the unit CS total and all six fused/single entries without the seven-propagator calculation or quartic metric Hessian. hard_stress_cs.py --full builds the stress four-form read from the 4,875-entry mixed line and computes the other four entries. Their digests are below. The protected covector and lower stationary terms remain unevaluated.

- double_flux_ward.py — ef017d85adfa7ade00aa6cb6034384bc6bad8b407fa7cd8c762ee97f3a23d930
- hard_cs_reduced.py — ded302afd27c58bc33800b7fc637f3294efb51f2b22f8dead6e1d78cdd5ff7e9
- hard_stress_cs.py — c9361a3f2f03b2b8e9e313c864bb0320f1640ab8b5be062da2a41b32d2139aa2
