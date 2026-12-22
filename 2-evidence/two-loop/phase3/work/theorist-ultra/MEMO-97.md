# What the strict insertion fixes, and which three-particle cut computes its residue

21 November 2026, 06:43 UTC. The project's strict Schwinger Ward identity fixes the missing spectator polynomial from Memo 96 in one specified representative. Its unintegrated dependence on the extra loop components is exactly quadratic. Three evaluations with a **single** spectator component suffice. There is also a finite three-particle spectral formula for the resulting tensor residues. It needs normal derivatives of the local source numerators. Even a log residue of \(\pi/22680\) can disappear if one sews just the on-shell values. These statements narrow the unitarity question to identifying the off-shell contact data.

## The evanescent polynomial of the specified representative

Use the ordinary endpoint and split-path Ward identity, including its one-loop bracket, on the pure CJS branch with strict eleven-dimensional Wick tensors, a fixed gauge, the specified Wick measure, infrared separation and matched lower 1PI/source data. This is the scheme in [the strategy proofs](../two-loop-strategy/TWO-LOOP-PROOFS.md) under “A strict eleven-dimensional Schwinger formula for the full breaking.” All following assertions about the CJS class are conditional on that identity and its comparison. In normalized Gaussian measure the extra weight \(U^\epsilon\) is exactly the integral of a scalar Gaussian in \(m=-2\epsilon\) extra momentum components. No external momentum or polarization has such a component. Give the denominators the full squared momenta and keep all tensor numerators strict. A cancellation of \(p_{\rm strict}^2\) leaves the collapsed graph and \(-\hat p_e^2 P_e\). Here \(P_e\) is the complete strict Ward numerator, with its original open indices and signs. The nonkinetic identities have the same common spectator Gaussian. Thus before its integration the extra numerator on that term is
\[
       - (v_e^tGv_e)P_e,\qquad
 G_{ij}=\hat k_i\cdot\hat k_j,\qquad
 -\mathbb E_m[v_e^tGv_e]=-\tfrac m2 v_e^t A^{-1}v_e=+\epsilon\Omega_e .
\]
The quotient multiplying \(\det G\) in the polynomial division of Memo 96 is zero here. This holds at fixed common Schwinger weight, before summing fractions with different denominators. It holds for arbitrary higher-derivative strict endpoints. It supplies no restriction on an independently postulated measure anomaly.

There is an explicit reconstruction. Define the binary quadratic \(W(x,y)=\sum_e\eta_e(v_{e1}x+v_{e2}y)^2P_e\), omitting the overall minus from the defect for convenience. On a common theta routing \(k,l,k+l\), let \(a,b,c\) be the path lengths. The numerators may be valued in any vector space. After dividing the spectator expectation of the defect by \(\epsilon\), its value is
\[
     [b W(1,0)+a W(0,1)+c W(1,-1)]/U .
\]
This follows from the decomposition of \({\rm adj}\,A\) into the three rank-one matrices with the displayed coefficients. In each reading one entire path has zero auxiliary charge and the other two carry equal squared charge. The test concerns gauge-fixed strict fields and their source vertices. A massive four-momentum or eleven-momentum obtained by dropping a spectator charge does not itself carry the original massless eleven-dimensional states. Conversely, the already known one-physical-normal formula on a ten-plane differentiates a different numerator.

## A simple phase space for every scalar master

Inject a Euclidean momentum \(q\) between the two hubs of a scalar homogeneous vacuum term after local Taylor expansion, keeping its three denominator powers \(a_i\). For an originally logarithmic term the UV residue is unchanged. A shift by \(q\) gains an inverse hard momentum in its difference. At \(q^2\ne0\) the three lines cannot all be soft; a single soft line has possible logarithmic radial resonance only in the Taylor degree of opposite parity, whose angular integral vanishes. When two momenta are soft they are independent integration variables and the third denominator is smooth. Analytic homogeneous extension from noninteger indices specifies power-divergent soft terms. Equivalently the following differential construction gives that extension directly. Keep common infrared subtraction for the original physical graph.

In odd \(D\), each power is a distributional Laplacian of the simple propagator,
\[
 (p^2)^{-a}=
 \frac{\Box_p^{a-1}(p^2)^{-1}}
 {\prod_{j=1}^{a-1}2j(2j+2-D)} .
\]
Use homogeneous continuation in \(D\) before taking the logarithmic Laurent coefficient. No denominator vanishes at odd \(D\). Convolution transfers each Laplacian to \(q\). For the basic three simple lines its positive-energy cut is compact at future timelike \(q\), \(s=q^2>0\) in Minkowski signature. With no factors of \(2\pi\) in the three \(\delta_+(p_i^2)\), its unnormalized volume is
\[
 \Phi_D(s)=c_D^2\,s^{D-3}
    B((D-2)/2,D-2),\qquad
 c_D=2^{2-D}\pi^{(D-1)/2}/\Gamma((D-1)/2).
\]
Indeed the two-body angular integral for masses \(\sqrt t,0\) is \(c_D s^{(D-4)/2}(1-t/s)^{D-3}\); integrate the complementary massless two-body volume over \(0<t<s\). With Euclidean loops divided by \(\pi^{D/2}\) the coefficient of \((q^2)^{D-3}/\epsilon\) is \((-1)^{D-3}2\pi^2\Phi_D(1)/\pi^D\). This also follows by taking the discontinuity of \((q^2)^{D-3-2\epsilon}\), and the beta integral fixes the normalization. Work on the Euclidean coefficient to avoid alternating the signature of later Laplacians. If the current power is \(n\), raising one path index \(j\) multiplies the coefficient by \(n(2n+D-2)/[j(2j+2-D)]\) and lowers \(n\) by one. This evaluates all logarithmic scalar masters from the ordinary simple cut. The [exact replay](ward_single_cut.py) agrees with the independent two-bubble gamma formula on **5,786 triples** through dimension 23, including **2,145** with a soft nonintegrable power before continuation. It reproduces both independent project source fixtures, \(1/826081027200\) and \(1/11978174894400\), in their respective units of \(\pi\). [Receipt and input hashes](ward-single-cut.json).

For a polynomial numerator retain three independent line momenta before imposing their sum. Integration by parts transfers the same Laplacians onto the numerator times the sum delta. Derivatives of the latter become external \(q\)-derivatives. Taking the simple cut now integrates **polynomial derivatives** on ordinary three-body phase space. This is an exact finite tensor procedure, including soft power extensions. For example in \(D=11\) the numerator \(p_1^2\) on powers \((4,4,4)\) is zero on the full simple cut. Its log residue equals the \((3,4,4)\) residue, \(\pi/22680\). The off-shell differentiation retains it. Using a transferred Laplacian on the *already restricted* numerator would lose it. Auxiliary \(q\) enters the vacuum rearrangement after extracting the strict tensor. Interpreting the two fictitious hubs as momentum-conserving physical CJS vertices would require a separate proof.

The phase-space representation supplies an independent route to the entire scalar operation. The existing project already performs that operation exactly. A change of scalar integration variables alone gives no revised cost or normalized measurement. What remains open is whether the differentiated CJS currents can be reconstructed from cheaper tree data with all contact and source terms fixed. On-shell unitarity for operator form factors is developed in [Caron-Huot and Wilhelm, arXiv:1607.06448](https://arxiv.org/abs/1607.06448); the application here uses the explicit homogeneous sunset and its distributional Laplacians.
