# Memo 16. A normalized polynomial Pfaffian for every bottom current

20 November 2026. For each ordered, independent five-wave bottom configuration the complete gauge-fixed critical field numerator of Memo 15 now has a single explicit formula over the whole open simplex. The input table has **681 rational monomials**. It gives all \(8^5\) input choices and all \(8^2\) physical endpoint entries. One principal Pfaffian and ordinary source-coordinate conversions suffice for a basis reading. The formula reproduces the three earlier labelled currents and gives a labelled five-gravitino current of \(-1/5040\). The rank onto the endpoint pair is exactly 64 at **every** interior point. If the five momenta are dependent, the whole first-normal current vanishes by DETERMINANT-SELECTION.md. These statements concern the open currents of the simple-pole normal prescription.

## The uniform chart

Use the momenta themselves as an ordered Witt basis of \(L\), put \(x=a_0=-\sum_l u_lQ_l\), and number the five coordinates of \(x\) from zero. Thus \(-1<x_0<x_1<x_2<x_3<x_4<0\) on the open ordered simplex. The final tangent momentum is \(x+(1,1,1,1,1)\). On a leaf use the four lower three-forms and four lower gravitini of Memo 14. At each end use the complementary upper eight states. Set \(U=\langle e_1,\ldots,e_4\rangle,\ \Omega=e_0\wedge\cdots\wedge e_4,\ f=f_0/a_0^{\rm end}\), where \(a_0^{\rm end}\) is the zeroth coordinate of that endpoint's tangent momentum \(a\). Use the four upper triples in \(\Lambda^3U\) and the four upper spinor fields \(u\otimes\Omega,\ u\in U\). The latter arise from the fixed-index pole sources \(u\otimes\iota_f\Omega\): at strict momentum the gamma trace vanishes and the Rarita numerator acts by the slash of \(a\). These upper states pair nondegenerately with the lower endpoint fields.

For regular recoil transfer the pair \(a,f\) to \(p(t),f\) by the null rotation fixing \(f\), with spin action \(1+\slashed v\slashed f/2\); here \(v=p-a-[(p-a)\cdot a]f\) is in the screen of \(a,f\). On \(u\in U\) this gives \(u-f(p\cdot u)\). In this adapted little spinor space \(\Sigma/\ker\slashed a=\Lambda^\bullet U\), the five null charges of degrees three and four kill the eight upper states. The six degree-two charges act on those eight states. The bottom and upper states on the seven legs now give a 42-dimensional effective quadratic charge space, with a 21-dimensional annihilator. The seed uses the five cyclic lower forms, upper triple 234 on the left and upper triple 123 on the right.

An exact symbolic CJS calculation of this single seed gives
\[
                   b(x)=4x_0x_4(1+x_0)(1+x_1).
\]
It is positive throughout the open simplex. The derivation in supercut_seed.py follows the ordinary coupled \(C,h\) vertices in order 01234, marking exactly one internal derivative as normal and retaining the tangent coordinates as polynomial variables. The result applies after relabelling any ordering. Hence the simple zero and the pure-spinor derivative statements of Memo 14 are uniform here. No further measurement or chart selection is needed at an interior point.

Use three creation operators at each leg. At a lower form with support triple \(T\), use the three charge pairs in \(T\); at an upper form use the three screen pairs containing its omitted label. Their complementary pairs provide the normalized annihilators. All three pairs at a given leg are in lexicographic order. Order the legs as left endpoint, the five successive external leaves, right endpoint. Acting on the local seed with any ordered subset of its three creators produces a definite signed rational multiple of a physical polarization. This gives an occupation mask and conversion coefficient for every basis state. The explicit sign relating the seven-state amplitude to the raw propagator convention of Memos 11–13 is minus when the left tester is a gravitino, plus otherwise. The right spinor tester uses the positive pole numerator. The component replays below verify both orientations separately.

Let \(P(x)\) be the normalized skew matrix of the seven-leg chart and \(I\) the joined occupation mask. Before the conversion factors the normal coefficient is \(b(x)\operatorname{Pf}P_I(x)\). Every upper-triangular numerator \(b(x)P_{ij}(x)\) is a polynomial of total degree at most five. Indeed a two-creation state on distinct legs has two fermionic slots in total, counting endpoint testers. The internal degree after removing the normal is at most five: each external form may be differentiated once at its vertex (by an integration by parts at the Chern–Simons cubic), and the remaining momenta are counted as in Memo 15. A pair on the same leg restores a pure form, of degree at most four in the tangent means. If it is an upper leg its conversion contributes at most one extra linear factor. For a single upper-fermion creator its endpoint momentum factor cancels the denominator in \(\iota_f\Omega\). The chosen screen directions and four-form spinor sources have no first-order transport correction. This proves the interpolation bound on the unprojected polynomial.

I computed the 210 independent numerator entries on an affine unisolvent rational grid of 252 interior points and reconstructed the polynomials by exact multi-index differences. Of these entries 120 are nonzero. They contain 681 monomials, with at most 12 in any entry. The clear-text table seven-pfaffian.json stores coefficients in the standard \(x_0,\ldots,x_4\) monomial basis. Four off-grid rational points were also checked directly against fresh charge sewings. bottom_current.py uses the table alone for its integrands. It implements changes of ordered basis, physical transversality, the spin lift of a permutation and the Grassmann sign of reordering external gravitini.

The rank assertion has a polynomial certificate. Across the six endpoint and fifteen leaf modes use endpoint rows \((2,1,18,20,19,0)\) and leaf columns \((3,4,16,14,9,5)\), zero-based in the 21-mode chart. The cross block is upper triangular on this minor. Its diagonal is
\[
 -x_0/4,\quad -1/4,\quad
 -{(1+x_0)(1+x_2)\over4(1+x_1)},\quad
 (1+x_0)/4,\quad -x_3/4,\quad 1/4 .
\]
No factor vanishes in the open simplex. To see why this gives the full endpoint rank, remove the exponentials of the endpoint-only and leaf-only two-forms by invertible changes on the two Fock factors. Each independent pair in the remaining cross two-form contributes a binary occupation correlated between the factors. Thus cross rank six gives Schmidt rank \(2^6\). This also rules out a uniform, smaller linear endpoint subspace for arbitrary bottom external states.

## Exact physical and integrated checks

The seven-leg calculation reproduces all 16,384 pure-form cases (1,962 nonzero) and all 16,384 cases with two upper gravitino ends and five form leaves (1,348 nonzero). Independent signed smoothings check mixed \(C,\psi\) ends in both orientations. A further direct component calculation takes external gravitini at positions 0,1,3,4. It includes the \(h\psi\psi\) frame and spin-connection variation, the Pauli variation, propagation of both metric and form currents, and the middle flux cubic. On both signed recoils all 1,024 configurations agree with the Pfaffian; 470 are nonzero. For directions/omitted labels \((1,2,0,0,1)\) the two intermediate sectors give \(11/201684\) and \(-1/201684\), totaling \(5/100842\) at positive recoil. This check tests four external gravitini and the relative graviton/form normalization.

Integrating the polynomial chart over the simplex and summing all 120 permutations reproduces \(-53/2520,\ 191/7560,\ 31/4320\) on the earlier three-form, gravitino and mixed entries. In each case the computation starts from the same 681 coefficients. For a new five-gravitino example take external \(f_{i+1\bmod5}\otimes e_i\), in Grassmann-label order \(0,1,2,3,4\); take the left tester \(e_4\otimes(e_1e_2e_3e_4)\) and right upper triple 123. In the signed kinetic units the ordered answer is \(-1/1013760\), and the labelled sum is **\(-1/5040\)**. All 120 orders contribute. The rational degree-seven quadrature suffices: the maximum remaining tangent degree with \(k\) bottom fermions and \(e\) spin ends is \(4+(k+e)/2\). For the three four-fermion tests in integrated_multifermion.py the ordered answers are \(-1/483840,\ 1/51840,\ 137/3628800\), but their full labelled sums all vanish. Neither a vanishing particular sum nor a surviving one determines an anomaly class.

## Beyond a common bottom frame

Keeping all sixteen physical charge directions on each of the seven legs gives a single 56-mode Gaussian on a nonzero-recoil ordinary cut. Use five additional creation modes from degrees three/four at each bottom leaf and zero/one at the upper ends. Charge column normalization follows from the free anticommutator \(\langle\xi,\slashed p\eta\rangle\), fixed in each leg by the already normalized degree-two pair. The seed and its normalization are unchanged. At three rational points the earlier 21-mode matrix is exactly the corresponding principal submatrix. The unrestricted regular reconstruction includes physical gravitons among its component states.

For an independent upper null rotation \(g_i\) on each of some leaves, first rotate the three-form at its strict external momentum, then transport the polarization by the original even recoil shear. On the physical charge space at a leaf, \(g_i\) is the exterior-spin lift of its projected skew matrix modulo \(e_i\wedge L\). The rotated seed is another pure state with vacuum coefficient one, because this rotation only raises the strict longitudinal weight. Its covariance matrix \(H_i\) follows by rotating its eight annihilators and eliminating the contraction block. With \(H=\bigoplus H_i\) and \(P_{\rm act}\) the unrestricted matrix on the active modes, its relative amplitude is
\[
 (-1)^{n(n-1)/2}\operatorname{Pf}
 \begin{pmatrix}P_{\rm act}&I_n\\-I_n&-H\end{pmatrix}.
\]
Expanding in creator occupation sets gives the same signed overlap. On the two independent rational rotations in rotated_physical_cut.py the three-leaf case gives \(-869/21609\) and the five-leaf case gives \(-198067/43218\), checked against the direct coupled field vertices. These are ordinary physical values at unit recoil, not yet the unprojected local normal coefficients on those configurations. The common-frame test is the unrotated \(160/21609\).

## Replays and scope

Run Python with bytecode caching disabled. For construction use symbolic_pfaffian.py --construct; the optional --save writes the canonical table. For exhaustive four-fermion comparisons use four_fermion_check.py --full. File SHA-256 values follow.

| File | SHA-256 |
|---|---|
| seven_leg_pfaffian.py | e01e085269f4acf4fa9283e5368a60755cf7a53ff804cbb85e06846cb8f93aaf |
| supercut_seed.py | 63cd2705c8012002324afdb79bab7efd468e3aaf099508f4e544e9027d98a1f8 |
| symbolic_pfaffian.py | 77fc49e0e24c89821de95b1b33d224da3089af836a43ad01ff9882fd51d90da2 |
| seven-pfaffian.json | 5c38029bb91b091325709e063399b41c2fbbade6dcf50fe95e66e3ac1e3af7ae |
| supercut_rank_certificate.py | cd5535804c70922399126264934b7a80c9d71a3343e1ffa575b025c3ef1669bd |
| bottom_current.py | 8653a40b32f24e68c2eea8b190be04a93f592ecf4a844e6fb02935eee5baef12 |
| seven_fermion_check.py | 4798865d20b27aa3554408c00a7d0dc716cd6d3dfcb66148e02ff656901c2d40 |
| four_fermion_check.py | 900c1e08bc19016f5f9688610461c781c8b444fed39eb735e3f2471dbb2713ca |
| integrated_multifermion.py | 943304189e1abb5c559b9f5c49def78ae1ffef6052b1101e2739dba89b78fbbd |
| full_physical_pfaffian.py | 8bf324375e358f4d5148660dee58a9c6d65e401322122e97c0a11ca0f105a085 |
| rotated_physical_cut.py | 43814d47033f6722c56b57d0234ad85cda19aeb9413d15ca320b752c0d3e0957 |

The new chart solves the state sums for the specified critical lines. The remaining question is how nonphysical directions reenter when the five inputs on a line come from different bottom frames, or when the SUSY ghost is inserted on a line. The other partitions of Memo 13 include such cases. The normalized detector additionally requires lower matched local data. I have not inferred a value for \([A_2]\) from these open-line computations.

