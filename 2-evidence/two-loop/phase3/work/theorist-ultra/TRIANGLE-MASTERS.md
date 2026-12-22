# Computing the shape-dependent local primitive with half-integer triple-K integrals

The three-singular-path contribution of Memo 7 is an ordinary coordinate-space triangle. Its dependence on the three real translation lengths is elementary to every fixed numerator order. This supplies a method to compute the ghost-zero local *difference* between a noncollinear nine-plane prescription and a collinear one. Enumerating and contracting the actual CJS vertices remains necessary.

For positions \(x_i\) and opposite side lengths \(p_i=|x_j-x_k|>0\), define the normalized scalar integral \(I_d=\pi^{-d/2}\int d^dX\prod_i[(X-x_i)^2]^{-A_i}\) by meromorphic extension if required. Write \(\alpha=d/2-1,\ \beta_i=d/2-A_j-A_k,\ \kappa=d-\sum A_i\). The exact identity is
\[
 I_d=\frac{2^{3-\alpha}}{\Gamma(\kappa)\prod_i\Gamma(A_i)}
 \int_0^\infty dx\,x^\alpha\prod_i p_i^{\beta_i}K_{\beta_i}(p_ix).
\]
To derive it, use Schwinger parameters \(\lambda_i\), put \(U=\sum\lambda_i,\ t_i=\lambda_j\lambda_k/U\), \(T=\sum_{i<j}t_it_j\). Then \(\lambda_i=T/t_i\), \(U=T^2/\prod t_i\) and the logarithmic Jacobian has absolute value one. The integrand becomes \(\prod dt_i/t_i\,t_i^{d/2-A_i}\,T^{-\kappa}e^{-\sum p_i^2t_i}\) divided by the three gammas. Schwinger expansion of the three Bessel functions gives the same expression. For the general triangle/triple-K connection see [Bzowski, arXiv:2005.10841](https://arxiv.org/abs/2005.10841).

Every scalar coordinate power from a rational eleven-dimensional path is half-integral, and \(d\) is odd. Hence \(N_i=|\beta_i|-1/2\) is a nonnegative integer. Set \(P=\sum p_i\). After the common factors, each of the finitely many choices \(0\le j_i\le N_i\) contributes
\[
 \prod_i\frac{(N_i+j_i)!\,p_i^{\beta_i-1/2-j_i}}
 {2^{j_i}j_i!(N_i-j_i)!}\,
 \Gamma(t)P^{-t},\qquad t=(d-3)/2-\sum j_i.
\]
One may continue \(d\to d+4\delta,\ A_i\to A_i+\delta\), which keeps all \(\beta_i\) fixed and shifts \(t\) by \(2\delta\). At \(t=-m\) the shape-dependent finite expression is \((-P)^m(H_m-\log P)/m!\); the common Euler constant and the derivative of the prefactor multiply the total pole. In the logarithmic scalar case \(\sum A_i=d/2\) with regular separated centres, that pole is independent of the shape. Differences of shapes thus eliminate the reference constant. Individual terms need not separately have a shape-independent pole.

Momentum factors on a path differentiate the corresponding centre. Polynomial coordinate moments from the Taylor expansion of external waves can also be reduced without tensor integration: in the Schwinger Gaussian replace each unpaired \(X\) by \(\sum\lambda_i x_i/U\) and each paired contribution by \(g/(2U)\). A term with \(r\) means and \(l\) pairs consequently shifts \(d\) upwards by \(2(r+l)\) and shifts \(A_i\) by the number of mean factors assigned to \(i\), with the usual rising factorials. Odd dimension and half-integral Bessel orders are preserved. Subtract derivative contact terms with the same distributional convention as the original kernels.

The script triangle_master.py computes the logarithmic scalar shape polynomial including cases with negative half-integer exponents. It checks that the perimeter logarithm normalized by the large-radius sphere coefficient is \(-1\) on 756 combinations of dimension, propagator powers and shapes, and recovers all four rational coefficients of CYCLIC-SHEET.md. SHA-256 0e61b518443cd49410c79d25ce5422f209bfa2e3fd023bce2f4f5bdf9122c010. The remaining calculation is to return these local primitives through the normal rotation/Gram comparison or evaluate the actual contracted ten-plane graph. The scalar reduction alone is not that return.
