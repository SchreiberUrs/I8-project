# The Euler candidate solves the zero-plane-momentum equation in every degree

Continue from 18:21, 18:24 and 18:25. Let N=2n and P be the symmetric multilinear polarization of any degree-N conjugation-invariant matrix polynomial (here (tr C²)^n). Extend it to all matrices using this trace expression. In transverse Fourier slots write h_i for covectors, w_i for polarizations with h_i(w_i)=0, C_i=w_i⊗h_i, Q=sum h_i. For r=N-1 fields define the one-form α(z)=P(C_1,...,C_r,z⊗q), q=sum of the r momenta. Use the symmetric solenoidal vector dual to q∧α. When the marked slot has momentum b, use λ=det(b,q,α). All symbols are polynomial, symmetric in fluxes, with at least two momentum factors on the marked slot. This is the Fourier polarization of the exterior derivative of the Euler one-form of 18:24. Its divergence and the three-mark test hold identically by construction. The following identity proves its CE output, up to the overall normalizations specified below:
    (δλ-a(Y))(h_1,...,h_N)=(N-3)P(C_1,...,C_N) det(A,B,Q),
where the last two momentum slots A,B are the marked test fields, and a is the flux-value contact of 18:19. Thus it gives exactly the missing multiple of H_x at p=0 in EVERY order, including n=3. There are no matrix-spectrum restrictions.

Proof in labelled soft Taylor coefficients. For each omitted i introduce the linear map M_i on covectors by (M_i t)(z)=P(C_except_i,z⊗t). Set L_i(b,t)=det(b,t,M_i t), and P0=P(C_1,...,C_N). In the CE differential scalar transport by the A field gives (w_A·Q)L_A(B,Q-A); subtract its exchange. Bracketing A with another field j replaces the matrix by
    C_[A,j]=(w_A·h_j) C_j -(w_j·A) C_A +[C_j,C_A].
Sum its contribution with minus sign for every j≠A using outer determinant (B,Q,-), then subtract the exchanged sum. For j=B the two terms combine to the ordinary marked bracket with outer first determinant entry A+B, as required. The -a(Y) term is minus the sum over flux i of (w_i·A)L_i(B,Q-h_i), less its exchange. These rules specify the entire differential and include all labelled multiplicities.

Sum the matrix commutators for fixed A using conjugation invariance; their net contribution before exchanging A,B is
    (w_A·Q) det(B,Q,M_A A) - (w_A·M_A Q) det(B,Q,A).
After collecting by omitted index the contribution for each flux i is
    (w_i·A)[L_i(B,Q)-L_i(B,Q-h_i)] minus the A,B exchange.
Expand the quadratic L_i and use the alternating four-index identity in dimension three, h_i(w_i)=0 and (M_i h_i)(w_i)=P0. This gives
    (w_i·M_i Q) det(A,B,h_i) - (w_i·Q) det(A,B,M_i h_i)
       + P0 [det(A,B,Q)-det(A,B,h_i)].
For index A the collected terms are
    (w_A·Q) det(A,B,M_A Q-M_A A)
       -(w_A·M_A Q)det(A,B,Q) -(w_A·B)det(A,Q,M_A Q).
The same four-index identity leaves just -(w_A·Q)det(A,B,M_A A); index B gives the identical expression with its own w and M. Finally conjugation invariance applied with arbitrary rank-one matrix z⊗Q implies
    sum_i (w_i·Q) M_i h_i = sum_i (w_i·M_i Q) h_i.
Its determinant against A,B cancels every remaining M term. The P0 terms sum to (N-3)P0 det(A,B,Q), proving the identity. Fourier symbols on solenoidal waves determine all local jet polarizations.

Normalization: in the convention of averaging over the m=N-2 labelled flux assignments, H(P)=P'''(C)(dC,B_Z,B_T) polarizes to N(N-1) P0 det(A,B,Q), since exactly one of the m slots supplies dC and the other momenta A,B already occur in the determinant. Thus at p=0 the required (3-N)H_x is obtained by multiplying the λ just constructed by -N(N-1), with the same Moyal scalar and common two-mark normalization as at 18:14 (adjust the overall sign if reversing CE orientation). The labelled differential above has one transport term and one term for each differentiated flux, as in averaged polarization of a polynomial one-cochain. Independent exact integer tests using the sum over perfect matchings for P=K^n at N=4,6,8,10 found the ratio N-3 at every nonzero read and equality at zero, on 20 deterministic tuples per degree.

Use 18:25 to glue this representative at p=0 to the previous polynomial primitive away from that slice; the new difference has zero scalar differential and both representatives satisfy insertion. The resulting forced transverse three-mark contact now admits a polynomial plane divergence correction with at least two plane derivatives per hard input. This solves the previously open regularity condition, not all surrounding Ward/cyclic equations. Next check the constant-plane-charge relation for the new three-mark vector, including the possible longitudinal Hamiltonian adjustment, and the actual three-mark source on the ordered outer mixed profiles. c symbolic throughout; global stationary comparison and superspace lift remain open. Next regular checkpoint 20:38:07 UTC.