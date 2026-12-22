# A closed five-graviton calibration polynomial in the on-shell double-copy representative

21 November 2026. I computed the complete plane-weighted pole of the two-loop five-graviton integrand proposed in arXiv:1505.02746 on the A19 five-wave testers. It takes five symmetric sextic invariants and a single polarization factor. All graph permutations, including both nonplanar topologies, are included. This supplies an explicit answer for that on-shell representative, with a smooth soft limit fixed by the known four-point pole. Using it for the matched gauge-fixed ordinary primitive still requires a comparison of representatives. The nine-wave calibration and the normalized anomaly remain open.

## The polynomial

Write the hard momenta as \(k_i\), with \(k_i^2=0,\ \sum_i k_i=0\). Take all five orthogonal to null \(u,v\), and choose the external metric tensors \(u^2,u^2,v^2,v^2,v^2\) in that order. Put \(s_{ij}=k_i\cdot k_j,\ p_j=\sum_{a<b}s_{ab}^j\), and \(t_6=\sum_{a<b<c}(s_{ab}s_{bc}s_{ca})^2\). For \(W=\log(g_N/g_M)\), normalized loop measures \(d^Dk/\pi^{D/2}\) on each loop, and the authors' stripped numerators with pure-spinor scalar normalization 2880, the strict pole weighted by \(W\) is
\[
 \pi (u\cdot v)^4\,v\cdot(\Pi_N-\Pi_M)v\,s_{12}^{\,4}\,S_6,\qquad
 S_6=\frac{73p_6}{26061750}+\frac{251p_4p_2}{104247000}
 +\frac{353p_3^2}{156370500}+\frac{p_2^3}{92664000}
 -\frac{443t_6}{69498000}.
\]
This is the coefficient of \(1/\epsilon\). The finite difference of the bare plane weights \(g_N^{-\epsilon}-g_M^{-\epsilon}\) carries the opposite sign; the individual charged absolute value is half the corresponding quarter-turn difference (Memo 101). To restore other conventions one must also specify the action, external wave and coupling normalizations. For adjacent invariants \((1,2,3,4,5)\) and unit polarization factor the result is \(553871\pi/231660\). These invariants define a generic algebraic on-shell tester over the complex numbers.

## Tensor reduction

A19's four marked gravitons are \(u^2,u^2,v^2,v^2\); the fifth weight-minus-two state is \(v^2\). For each cut configuration the momenta and these vectors span at most eight dimensions. Generically a spectator circle orthogonal to their span gives the strict 11D to type IIA tree-state identification. The external metric dyads have zero trace and no circle component. The ten-dimensional state sum is therefore a natural source of strict cut data on this sector. This observation alone is insufficient to lift an integrated lower-dimensional identity with surface terms.

All scalar SYM numerators vanish by the unpaired transverse weight. The open-index vector has only the \(v^m\) component; epsilon terms vanish by repeated vectors. Specializing the authors' published FORM tensor gives the particularly short identity, valid for any partition \(I|ab\),
\[
 \langle T^m_{I|a,b}\rangle=(u\cdot v)^2\,s_{12}^2\,s_{ab}\,v^m.
\]
The paper's scalar \(s_{ij}\) equals half the mass squared. Parse the original file by SHA-256, discard explicit \(k\cdot e\) and alternating-tensor terms, and retain 95 tensor monomials. For each of the ten assignments of the two \(u\)'s, the residual cubic polynomial in five independent adjacent invariants equals \(s_{12}^2s_{ab}\) coefficient by coefficient. Here the indices \(1,2\) in \(s_{12}\) denote the original two \(u\)'s. This proof uses equality of cubic polynomials; the 360 further permutation checks are controls. [Author component data](https://www.southampton.ac.uk/~crm1n16/pss.html), [Mafra and Schlotterer, arXiv:1505.02746](https://arxiv.org/abs/1505.02746), [projection](pentabox_vector.py), [reduced cubic coefficients and source hash](pentabox-vector.json).

After factoring out \((u\cdot v)^2s_{12}^2\), numerators (a,b,c) are respectively \(s_{45}\ell\cdot v,-s_{45}\ell\cdot v,(s_{34}\ell+s_{12}r)\cdot v\), in the local labels of each graph. The double copy squares these scalars; the three double-box numerators vanish. For Schwinger path times \(a,b,c\), the two-loop Gaussian matrix is \(\left(\begin{smallmatrix}a+c&c\\c&b+c\end{smallmatrix}\right)\), with \(U=ab+ac+bc\). The conditional expectation of \(W[(x\ell+yr)\cdot v]^2\) is
\[
 v\cdot(\Pi_N-\Pi_M)v\,\frac{a y^2+b x^2+c(x-y)^2}{2U}.
\]
Whiten the two Gaussian vectors by a common nonsingular mixing in loop space. Both plane Grams acquire the same squared determinant. For one unit-variance Cartesian Gaussian vector \(z\), conditioning on it replaces \(W\) by \(\log(|\Pi_N z|^2/|\Pi_M z|^2)\) in expectation. The second-moment size bias shifts the two-dimensional chi-square shape by one in the selected plane; its digamma increment is one. Reversing the whitening gives the displayed covariance. All tangent shifts are invisible to this argument.

## Scalar integration and uniqueness check

The extra \(1/U\) raises eleven to thirteen dimensions. Multiplication by a path time is the sum of one power increase on each edge of that path. Expand the second Symanzik exponential to order four to get the overall logarithm; lower terms have different external degree. Each graph two-forest contributes its complementary three proper times times the squared momentum of either component. At five massless legs all nonzero invariants are \(2s_{ij}\). Choose a multiset of four such forests with edge multiplicities \(e_j\) and forest multiplicities \(m_F\). For graph path \(i\) put \(A_i=\sum_{j\in i}(1+e_j)\). Its scalar pole for the time insertion on path \(i\), divided by \(\pi\), is the forest's four squared momenta times
\[
 \frac{\prod_j e_j!}{\prod_F m_F!}\, A_i\,R_{21}(A+\mathbf e_i),\qquad
 R_d(a)=\frac{\prod_{h=1}^3\Gamma(d/2-a_h)/\Gamma(a_h)}
 {2\pi\Gamma(d/2)} .
\]
The \(A_i\) counts which propagator receives the extra time. The remaining denominator shift by eight dimensions is from \(U^{-4}\) in the fourth exponential term. The three ordered graph templates have respectively 23, 20 and 20 nonzero forests. Their fourth powers collect into 70, 210 and 330 quartic monomials. Apply the \(1/2\) from the covariance, the symmetry factors \(1/2,1/4,1/4\), and sum all 120 permutations. [Forest replay](pentabox_forest.py) and [exact scalar kernels](pentabox-forest.json).

After the \(s_{12}^4\) factor the result is fully symmetric in the five legs. The ten edge invariants have five independent row-sum conditions. For each permutation \(g\) of five labels, divide its characteristic polynomial on the five vertices by that on the ten edges, in the form \(\det(1-tg_{\rm vertices})/\det(1-tg_{\rm edges})\). Averaging the degree-six Taylor coefficient gives invariant dimension five. Five rational sites give an invertible evaluation matrix for the five displayed invariants. This proves equality of the full polynomial from five exact forest sums. Ten additional sites check it. As \(k_5\to0\), \(4 S_6\) equals the stripped four-graviton normalized scalar box pole of Memo 7 on the entire four-point on-shell variety. In particular it recovers both coefficients 438 and -53 with the physical Mandelstams \(2s_{ij}\). [Invariant and soft-limit replay](pentabox_bose.py), [basis, exact coefficients and determining sites](pentabox-bose.json) and [four-point reference, arXiv:hep-th/9802162](https://arxiv.org/abs/hep-th/9802162).

## Scope of the result

This is a closed evaluation rule at arbitrary five-point kinematics in the proposed double-copy representative. The five-wave answer can be removed by a closed lower action in the existing calibration logic. The result measures the cost of integrating a whole charged amplitude once its integrand is known. It does not yet certify the matching of that representative with the gauge-fixed exceptional cuts, or assign any value to the ghost-one class. The next direct checks are a full physical state sum on a genuine five-wave maximal cut and the independent soft background variation of the stationary four-graviton functional.
