# A null second normal does not act as a second nondegenerate normal

The classical separation on a degenerate nine-plane makes it worth asking whether its *two linearly independent* normal linear forms suffice for the Ward-preserving transverse-determinant argument. The distinction can be seen even in real Lorentzian signature, where both linear forms are real and no complex power of a holomorphic variable is required. The following is a limitation of that regulator construction, not a determination of the class.

Let \(u^2=v^2=0,\ u\cdot v=1,\ n^2=1\), with \(n\) transverse to both. The external plane is \(H=u^\perp\cap n^\perp\); it has radical \(\langle u\rangle\). For loop momenta \(k_i\), \(i=1,2\), set \(a_i=k_i\cdot u,\ b_i=k_i\cdot v,\ c_i=k_i\cdot n\). Translations by the radical of \(H\) shift the conjugate variables \(b_i\) freely. On every interior Schwinger point the \(b\)-dependence of an ordinary scalar theta phase is a Fourier character \(\exp(i b^t A a)\), up to normalization of \(A\), with \(A\) invertible. There are additional terms independent of \(b\); the external \(a\)'s vanish. Consequently the integral in \(b\) is \((2\pi)^2\delta(a)/|\det A|\). A polynomial in \(b\) produces only finitely many derivatives of this delta. This is a distributional Fourier identity, and does not require absolute convergence of a Fresnel integral. Any translation-invariant multiplier in the normal projections is independent of \(b\).

In particular set \(d=a_1c_2-a_2c_1\), the determinant of the two real normal linear forms. A smooth weight \(W(d)\) gives exactly \(W(0)\) on the scalar Schwinger integrand. It supplies no UV damping if \(W(0)\ne0\). At fixed tensor degree, \(|d|^s\) and its requisite derivatives vanish at \(a=0\) for all sufficiently large positive real \(s\). Continuation of those interior Gaussian values is identically zero. Recovering the unweighted answer would require additional data at zero modes or proper-time boundaries. This rules out simply inserting the same determinant power used on a nondegenerate two-plane. It also explains why choosing a contour prescription with a second null vector introduces new matching information.

There is an exact way to see the singularity while approaching \(H\) from ordinary nine-planes. Set \(u_\tau=u+\tau v/2\), and use a unit normal frame in \(\langle n,u_\tau\rangle\). Continue the scalar Gaussian tensor formulas from Euclidean nondegenerate data. Tilt its two-loop transverse Gaussian by \(|\det X|^{2s}\), divided by its scalar expectation. If \(k_c\) is a loop combination of routing covariance \(r=c^t A^{-1}c\), the squared length of the null tester's normal projection is \(1/\tau\) and that of its tangential projection is \(-1/\tau\). For the single combination, integrating out the other loop tilts the two-dimensional normal radial density by \(|x|^{2s}\). The two Gaussian factors therefore give
\[
 \mathbb E_s e^{z k_c\cdot v}
 = e^{-w}\,{}_1F_1(1+s;1;w)
 = {}_1F_1(-s;1;-w),\qquad w=\frac{r z^2}{4\tau}.
\]
It follows that for every \(m\ge1\)
\[
 \left.\partial_s\mathbb E_s(k_c\cdot v)^{2m}\right|_{0}
 =\frac{(-1)^{m+1}(2m)!}{m\,m!}
     \left(\frac{r}{4\tau}\right)^m .
\]
The scalar tilt has been normalized away, and this tower is already present at *first order* in \(s\). The marked integral \(m=1\) is \(r/(2\tau)\). Thus a single evanescent factor times an overall pole does not imply only a simple pole in the degenerating normal metric. Terms through any finite numerator rank are bounded and computable by polarization. The result quantifies the tensor problem left by a scalar comparison. Exact replay null_normal.py checks the Kummer coefficients by independent normal/tangent moments and rational interpolation at three scales. SHA-256 b3a803960a27f177df89ffa6d58350839c8c38f8fe244a17f6c5469312810c79.

For a meromorphic family of local primitives \(B_\tau\) in a common external chart one can nevertheless isolate exactly what must be computed. If \(A_\tau=s_\tau B_\tau\), \(s_\tau=s_0+\tau s_1+\cdots\), \(B_\tau=\sum_{j\ge-m}\tau^j B_j\), and \(A_\tau\) is regular, then
\[
 [A_0]=\Big[\sum_{j=1}^{m}s_j B_{-j}\Big]\quad\text{in }H^1(s_0).
\]
Equivalently \(\tau^mB_\tau\) gives a lift through \(m-1\) orders of the degeneration, and its \(m\)-th obstruction is \(A_0\), with the standard lower-lift ambiguity. The formula is conditional on the specified meromorphic family and compatible plane symmetries. Discarding its polar coefficients or taking only the constant term of the primitive loses precisely this contribution. The setup and the parabolic symmetry required by the classical test are in work/two-loop-strategy/TWO-LOOP-PROOFS.md, “Degenerate momentum planes”.
