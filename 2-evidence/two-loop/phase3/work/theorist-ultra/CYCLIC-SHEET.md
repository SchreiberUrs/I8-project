# A cyclic sign choice pinches a genuine logarithmic eleven-dimensional graph

With three distinct real normal translations, two vertices see the other points on the same side and one sees them on opposite sides. Their three sign products sum to \(1\). If the three directed signs could be chosen in a cycle instead, the sum would be \(-3\). A mixture of those values could formally eliminate the \(1/3\) contact. Complex continuation of the directions can flip square-root sheets of the three pair separations independently away from collinearity. The following exact example shows why returning to the collinear ten-plane prescription on the cyclic sheet is singular.

Take an eleven-dimensional scalar theta with propagator powers \((1,5,5)\). Its translated position representation, after stripping constant Riesz factors, is the scale-subtracted integral
\[
 I(x_1,x_2,x_3)=\operatorname{FP}_{R\to\infty}
 \int_{|X|<R}\frac{d^{11}X}
 {|X-x_1|^{9}|X-x_2||X-x_3|}.
\]
The arbitrary reference scale affects only an additive constant. Set \(r=|x_1-x_2|,\ s=|x_1-x_3|,\ c=|x_2-x_3|,\ P=r+s+c\), and let \(\Omega_{10}\) be the area of the unit ten-sphere. Then
\[
 \frac{I}{\Omega_{10}}=-\log P+
 \frac{c}{P}+\frac{3c^2}{7P^2}+\frac{4c^3}{21P^3}+\frac{2c^4}{35P^4}
 +\text{constant}.
\]
In particular the singularity is present at scale degree zero. When all positions scale with \(t\), the answer is the universal \(-\log|t|\) plus a finite function of the shape. The latter diverges on the cyclic collinear sheet. In the normalized loop measures of Memo 7 the coefficient of \(\log|t|\) is \(-\pi/1296\).

For a derivation take the Laplacian in \(x_1\). The fundamental solution gives \(-9\Omega_{10}/(rs)\). The variable \(z=(r+s)/c\) satisfies the prolate-coordinate equation, so a solution \(I/\Omega_{10}=-\log c+f(z)\) obeys
\[
 (z^2-1)f''+10zf'=-9,\qquad
 f'=-9\,\frac{\int_1^z(u^2-1)^4du}{(z^2-1)^5}.
\]
Regularity on the physical segment fixes the integration constant. The claimed solution has the correct logarithm at infinity and is bounded at the foci. Its difference from the subtracted Newton potential is an entire bounded harmonic function of \(x_1\). Translation, rotation and scale fix the residual additive constant. Equivalently substituting the rational expansion in \(1/(1+z)\) into the ODE gives its four coefficients successively.

For real collinear points the largest of \(r,s,c\) equals the sum of the other two. Multiplying any subset of the three lengths by minus signs implements the associated sheet changes of the half-integral singularities. Exactly the two opposite cyclic orientations give \(P=0\). The coefficient \(2/35\) of the fourth-order shape pole is nonzero, and all branches also carry the indicated perimeter logarithm. Winding the logarithm itself adds a constant, without removing this pole. With a generic common linear opening away from the line, the vanishing signed perimeter is quadratic in the opening. Thus simply setting the tangent opening to zero after sheet continuation is not a regular evaluation, even after first removing the common scale logarithm. A putative subtracted cyclic prescription would require its own local shape counterterms and the Ward terms from tangent shifts of the backgrounds. Their finite effects are exactly what a naive sign replacement omits.

This is a graph-level obstruction to a particular shortcut. It does not show that every complex regulator fails. Exact replay cyclic_sheet.py checks the ODE coefficients, normalized logarithm, and all eight sign patterns. SHA-256 11fdba012d3e6bc2daa207c78dec94e3880e102c96943f714d061a525cdfcf74.
