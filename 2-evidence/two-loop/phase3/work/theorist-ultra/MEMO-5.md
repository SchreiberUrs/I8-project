# Memo 5. A collapsed source vertex is visible on a pure-gauge wave

20 November 2026. The two strict open-chain normal derivatives in Memo 4 have a contact ambiguity if one restores the cut on the central edge. The ambiguity matters in CJS. An actual product of its cubic action vertex and its quadratic supersymmetry transformation fails the pure-gauge decoupling test on exact null waves. Both Bose orderings give the same nonzero sign. These statements concern the inputs to a unitarity calculation. The matched anomaly is still unknown.

## Which cut loses which coefficient

At a rank-five strict null configuration write the two residual normal momenta as \(q n,r n\), \(n^2=1\), after cutting the other inverse propagators of the two chains. Their tangent momenta lie in a common maximal isotropic five-space. At the fixed tangent point the two-chain algebra contains \(\mathbb C[q,r]/(q^2,r^2)\). The central edge has a tangent shift in that space, so its inverse propagator has image \(D_c=\pm2qr\). Restoring the central cut kills the mixed coefficient. Equivalently replacing a pre-collapse numerator \(N\) by \(N+D_c L\) leaves every full central-edge cut unchanged, even at nearby on-shell external data. Its two-chain mixed read changes by \(\pm2L(0)\). This also follows on the four signed exact smoothings of Memo 4. At order \(tu\), terms even in either sign drop out and the product of the two normal components remains. This calculation is on the fixed tangent slice; it makes no assertion about the full scheme at all tangent points.

The extra datum has a precise location. Leave the central edge uncut and keep the four legs at its contracted vertex. A complete calculation at this level needs the contact part in a consistently matched basis. Bare graph numerators on the fully cut theta cannot provide it. Generalized unitarity with submaximal cuts, local inputs and separately fixed rational terms remains an option.

## A bare CJS source test

Use the complex Witt basis \(e_i\cdot f_j=\delta_{ij}\) for \(1\leq i,j\leq5\), supplemented by \(n^2=1\). Take \(\gamma(e_i)\) as exterior multiplication and \(\gamma(f_i)\) as twice contraction on \(\Lambda^\bullet\mathbb C^5\). For a decomposable \(p\)-form, write \(\gamma(F)\) for its unit-weight antisymmetrized Clifford word. Strip the common factors of \(i\) from Fourier differentiation, the action normalization and spinor bilinear. The CJS flux part of \(\delta_\xi\psi_v\) is
\[
 T_v(F)\xi=\{\gamma(v\wedge F)/12-\gamma(\iota_v F)/6\}\xi
          =\{\gamma(v)\gamma(F)/12-\gamma(\iota_v F)/4\}\xi .
\]
All gamma contractions in this memo are eleven-dimensional. The formulas for both the transformation and the ordinary vertex below are equations (2.1) and (2.3)–(2.6) in Michishita, [arXiv:1606.08171](https://arxiv.org/html/1606.08171v2).

Fix a flat coordinate frame, a constant commuting supersymmetry ghost \(\xi=e_4\wedge e_5\), momenta \(p=e_1,\ k=e_2\), and a diffeomorphism parameter \(X=f_2\). The coframe perturbation \(p_\mu X^a\) is the infinitesimal pullback of the flat frame. The first three-form has polarization \(A_1=f_3\wedge f_4\wedge f_5\) and field strength \(F_1=k\wedge A_1\). It is transverse and on shell. Differentiating the coframe and inverse frames of the flux transformation, at fixed coordinate potential and spinor, gives the bilinear component
\[
 B_v=R^\psi_{,eC}(p\otimes X,C_1)_v\,\xi
    =(v\cdot p)T_X(F_1)\xi-T_v(p\wedge\iota_X F_1)\xi .
\]
For the symmetric frame take half the sum under \(p\leftrightarrow X\) in this formula, without changing the physical momenta in \(F_1\). The symmetric coframe represents the same metric gauge wave. These are two specified coframe coordinates.

A useful independent output check takes \(v=e_3\), and the spinor row \(s\) equal to \(+1,-1\) on the one-forms \(e_1,e_2\), zero elsewhere. It satisfies \(s\gamma(p+k)=s\gamma(v)=0\). Thus \(s v^\mu\) is a transverse gamma-traceless free Rarita–Schwinger test row. Direct evaluation gives \(s B_v=1\) in the pure-frame convention and \(1/2\) in the symmetric one. The gauge transformation of the coordinate three-form gives the separate Lie term with field strength \((k+p)\wedge A_1\); its \(s T_v \xi\) read is zero. This is compatible with covariance of the vector-spinor output, which itself undergoes a Lie derivative.

## Sewing to the actual cubic vertex

Replace the test row by an ordinary CJS three-point current. Take a gravitino of momentum \(r=e_3\), vector polarization \(t=e_4\), and dual spinor \(d\) that extracts the coefficient of \(e_1\wedge e_2\wedge e_5\). It obeys \(d\gamma(r)=d\gamma(t)=0\), \(t\cdot r=0\), and \(t\) is independent of \(r\). A second three-form has momentum \(z=-p-k-r\), polarization \(A_2=e_2\wedge e_5\wedge f_4\), field strength \(F_2=z\wedge A_2\). Both form polarizations are transverse and give nonzero field strength. All four momenta are null and sum to zero. Slot indices of \(B\) are paired by the inverse eleven-dimensional metric, including the normal.

Use the Pauli expression
\[
 d\,t_\mu\big(\Gamma^{\mu abcd\nu} B_\nu+
 12\,g^{\mu a}\Gamma^{bc} B^d\big)(F_2)_{abcd}.
\]
This is one orientation of the two Majorana slots, with its common action factor suppressed. Differentiating the action for two distinct gravitino slots supplies the common Majorana factor. The displayed values use precisely the oriented expression above.

| Coefficient in the flux source | Rank-six Pauli term | Rank-two Pauli term | Total |
|---|---:|---:|---:|
| \(p\otimes X,C_1\), sewn to \(F_2\) | 24 | 24 | 48 |
| \(p\otimes X,C_2\), sewn to \(F_1\) | 24 | 24 | 48 |
| Symmetric frame, \(C_1\), sewn to \(F_2\) | 12 | 12 | 24 |
| Symmetric frame, \(C_2\), sewn to \(F_1\) | 12 | 12 | 24 |

For this fixture \(F_1\wedge F_2=0\) since both contain \(e_2\). Consequently the candidate term \(S_{CCC}\,R^C_{,e\psi}\), which is proportional by integration by parts to \(\delta C\wedge F_1\wedge F_2\), is zero. The two-ordering Pauli result survives Bose symmetrization of the two forms. Other terms of the classical Ward identity include the variation of the ordinary quartic vertex.

The input in the coframe slot is longitudinal. Therefore the displayed individual tensor \(S_{\psi\psi C}\,R^\psi_{,eC}\) does not descend separately to physical external state classes. The strong Ward hypothesis of the component sewing theorem in loop/two-loop-C/outbox/REPORT-C-0001.md cannot simply be transferred from ordinary three-point Pauli vertices to this source corner. A group of graphs with its compensating contacts might descend. The calculation neither tests that group nor assigns a value to a product of hard loop currents, the symmetry factors, the calibration, or the cohomology class.

## Replay

Run the following three Python files in this folder with bytecode caching disabled. The first verifies the external Ward conditions, all tangent Clifford anticommutators and both flux formulas. The second contracts the central index in all eleven directions. The third exchanges the two form assignments and compares Clifford recursion with direct antisymmetrization over all six gamma positions. Each script verifies hashes of its upstream project text or code inputs.

| File | SHA-256 |
|---|---|
| source_corner.py | 41c3045382d6778c5ee896818392cb99b54401a7aa9fd0e85a30df3911a6bd17 |
| crossed_corner.py | eea0a2924afc18a7a2e7d24f7dabe609c7613bcfb3ef97ba94af9afd3492252c |
| source_permutations.py | d050c849404b4271228fe3f9dadd84260786fab52ddcd48303b1f5db08a4b4a1 |

Next I will check how this contact is redistributed by the quartic action and whether a closed one-loop symbol description simplifies the full pair of currents. These are complementary checks on a physical-sewing shortcut; the lower matching comparison remains necessary.
