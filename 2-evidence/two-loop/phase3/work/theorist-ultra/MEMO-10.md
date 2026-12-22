# Memo 10. A signed multiplet calculation in the pure-metric sector

20 November 2026. Two distinct calculations can now be compared. An open gauge-invariant gravitino curl has a nonzero current on the two-graviton vacuum solution of Memo 8. In the parity-even, unmarked one-loop determinant the complete CJS multiplet cancels through three gravitational perturbations, at the level of each heat-kernel order. At four perturbations an explicitly determined degree-eight Lorentz tensor multiplies scalar boxes. This gives an independent derivation of a known control for the hard coefficient that enters the circle comparison. The two-loop anomaly with a supersymmetry source remains unmeasured.

## Which spin trace cancels

Work in a geometric background gauge on a formal Ricci-flat metric with vanishing flux and gravitino. Let \(V\) and \(\Sigma\) denote the eleven-dimensional vector and the complexified 32-dimensional spin representation. Factor \(1/2\) out of the real parity-even effective action. The signed virtual bundle for the remaining squared kinetic operators is
\[
 {\cal V}=(\mathrm{Sym}^2 V-2V)
  +(\Lambda^3 V-2\Lambda^2 V+3V-4)
  -\tfrac12(V-3)\Sigma .
\]
These are de Donder gauge, the three-form Lorenz ghost tower, and a vector-spinor Dirac operator with three spinor ghost determinants. The last \(1/2\) combines the Majorana Pfaffian with passage to the squared operator relative to a real boson. Algebraic frame gauge factors have no propagating hard symbol. Work on a product with flat normal for the fixed-normal-momentum read below. We concern the even determinant, with no parity-odd determinant phase. For standard arbitrary-dimensional determinant and ghost conventions see [Hoover and Burgess, arXiv:hep-th/0507293](https://arxiv.org/abs/hep-th/0507293); for the first-order CJS vertices see [Michishita, arXiv:1606.08171](https://arxiv.org/abs/1606.08171).

Each minimal operator on this vacuum is the same *polynomial in the representation generators*:
\[
 L=\nabla^*\nabla+E,\qquad
 E=-\sum_{i<j,\ k<l}R_{ij,kl}\,T_{ij}T_{kl}.
\]
Choose \(T_{ij}e_j=e_i,\ T_{ij}e_i=-e_j\) and \(R_{ij,ij}=K_{ij}\) for positive sectional curvature. On forms this is the Hodge curvature term. On symmetric tensors it gives the two Ricci terms minus twice the Riemann action, the de Donder Lichnerowicz operator. On vector-spinors its spin-spin and vector-vector terms are scalar-curvature and Ricci terms and vanish here. The cross term is \(-\sum_{i<j}\gamma^{ij}R^{V}_{ij}\), exactly the twisting term in the squared Hermitian Dirac operator in these signs. The separate spinor and vector ghosts have zero curvature potential here. The principal scalar part of \(L\) is common to all bundles and \(\nabla=\partial+\omega^{ij}T_{ij}\). These observations use the vacuum equations, including nonlinear gravitational returns at the order under study.

For every word of length less than eight in genuine Lorentz generators, its trace on \({\cal V}\) vanishes. The weight computation is short enough to state explicitly. On a Cartan subalgebra take vector weights \(0,\pm x_i\) and spin weights \((\pm x_1\pm\cdots\pm x_5)/2\). Count sums of three distinct vector weights for \(\Lambda^3\), pairs with replacement for \(\mathrm{Sym}^2\), and the remaining terms as displayed. In \(\chi_{\cal V}(e^X)\) every Taylor coefficient below degree eight vanishes. For degree eight the coefficients for one monomial of exponent pattern \((8),(6,2),(4,4),(4,2,2),(2,2,2,2)\), including Taylor factorials, are respectively
\[
 (1,-4,6,4,-40)/256 .
\]
Independent sign changes eliminate odd exponents. The character is invariant, so this Cartan identity polarizes to the symmetric trace on the full algebra. Interchanging adjacent generators produces their commutator, a single generator. Induction on word length therefore kills arbitrary ordered words through length seven and makes the degree-eight trace fully symmetric. This proof directly includes the covariant ghosts. The corresponding physical little-group Euler multiplet is classical; see [Brink, Ramond and Xiong, arXiv:hep-th/0207253](https://arxiv.org/abs/hep-th/0207253).

In a local frame the order-\(r\) metric coefficient in an expansion of the heat kernel contains at most \(2r\) generators per word. A connection carries a single generator, a curvature potential carries two, and both cost at least one metric perturbation. A product of two connections costs two perturbations. The scalar free transport carries none. The bound holds before Gaussian integration, at every coefficient of proper time, also with fixed tangent external momenta and fixed normal momentum. A parallel transport used to identify off-diagonal frames introduces at most one generator per metric perturbation. It follows that every unmarked parity-even signed heat coefficient through three waves vanishes, locally and with its derivatives. More generally an insertion of a *common* Lorentz word of degree \(d\) gives zero while \(2r+d<8\). A projection on a particular species or a field-changing BV vertex does not satisfy this common-word hypothesis.

## Four-wave term and the hard coefficient

At four waves the degree bound can be saturated only with four **linear curvature potentials**. Thus the entire spin dependence is
\[
 {\cal K}=\operatorname{Tr}_{\cal V}\big[E(R_1)E(R_2)E(R_3)E(R_4)\big].
\]
It is independent of ordering. All terms involving geometric connections, nonlinear returns, or scalar metric perturbations have fewer generators. In the Fourier expansion of the logarithm the four potentials have no loop derivatives, so the parity-even four-graviton answer is an ordinary scalar-box sum, with its tensor determined by the polynomial above. This is consistent with [Green, Gutperle and Vanhove, arXiv:hep-th/9706175](https://arxiv.org/abs/hep-th/9706175) and [Russo and Tseytlin, arXiv:hep-th/9707134](https://arxiv.org/abs/hep-th/9707134).

For the fixed-\(q\) tangential measure \(d^{10}\ell/\pi^5\), the hard \(q^{-2}\) coefficient of an ordered box is
\[
 \tfrac12\int_{\Delta_3}(s\alpha_1\alpha_3+t\alpha_2\alpha_4)^2
       =(2s^2+st+2t^2)/5040.
\]
For example analytic scalar integration gives \(\Gamma(-1+\epsilon)(q^2+Q)^{1-\epsilon}\), whose \(Q^2/q^2\) coefficient is \(1/2\). Summing the three channels gives \((s^2+t^2+u^2)/1440\). In the Euclidean \(+\tfrac12\operatorname{Tr}_{\cal V}\log L\) convention the labelled answer is \(-{\cal K}(s^2+t^2+u^2)/1440\): the fourth log coefficient is \(-1/8\), and each channel has eight labellings. The known scalar factor is reproduced without assuming a gauge-specific cancellation of non-box graphs. No external Einstein amplitude normalization has been assigned to \({\cal K}\) in this calculation. The strategy's compact coupling includes its Newton constant, Fourier volume and KK sum.

For a check directly on the kinetic curvatures, choose a diagonal algebraic Weyl tensor \(K_{12}=K_{34}=1,\ K_{13}=K_{24}=-1\). Pure-gravity, three-form and Majorana gravitino determinant sectors give respectively \(576,320,-512\) on four identical potentials, for a sum \(384\). On the diagonal-metric part the graviton endomorphism is \(-2K\), on an off-diagonal component it is \(2K_{ij}\), and on a coordinate form \(I\) it is \(-2\sum_{i<j\in I}K_{ij}\). On vector-spinors write \(\psi_i=\gamma_i\eta_i\) without summing; the twisting endomorphism becomes \(-K\) on each of the 32 spin components. These formulas give independent ordered-product checks also on several noncommuting matrices of diagonal sectional curvatures. An algebraic Weyl tensor in this check need not itself be a single external plane wave.

## What remains in the signed two-loop question

GRAVITINO-CURRENT.md gives the complementary physical open read. In the stated unit conventions two transverse gravitino curls yield \(-19S^6fg/72648576\); two differentiated form strengths give \(+S^6fg/504504\). No individual metric heat operator or physical open line can replace the virtual trace. Conversely the crossed BV contraction has species-changing tensors and derivative marks at its two junctions. The length-eight identity alone cannot be applied to its two lines. The outstanding algebraic question is whether the *summed junctions*, on the actual protected read, can be represented by common Lorentz words or by a supersymmetry extension with a comparable filtration.

Exact self-contained replay multiplet_heat.py, SHA-256 86998f466bddbd77884a87532f18f2fb3afb168005d385f4a89d4a0e2393e58a, enumerates every Cartan monomial orbit through degree eight, tests ordered products of physical curvatures, and checks the crossed box coefficient. Its defining inputs are the explicit representation and curvature formulas above. The independently pinned gravitino_heat.py replay is described in the companion note.
