# The complete lower calibration can use momentum rank at most six

21 November 2026, 05:15 UTC. **The eight remaining native nine-particle cubic coefficients of Memo 87 vanish.** No arity of either the absolute or native closed first-contact problem requires ordinary momenta of rank seven. I removed every such stage and reran the complete lower allocation. It reaches zero residual capacity at **2,200,867 lower physical products**. The complete forecast remains **2.3673033992 x 10^15 worker-seconds**, including 65,276 upper products. This result gives a six-dimensional kinematic support bound for the lower calibration. Its external physical states are still the full supergravity multiplet.

## Why four columns suffice

Fix a real velocity three-plane \(U\) orthogonal to the fourth tangent \(e\), and evaluate the alternating cubic on its oriented volume. Write the eight-spinor as \(A\otimes B\), with \(A\) the two-spinor of \(U\) and \(B\) the complementary four-spinor. The charge-minus-one coefficient is a \(\mathrm{Spin}(3)_U\) singlet. Each rotation of \(e\) into \(u\in U\) gives the contraction with the residual label metric and \(\Omega_u\in\mathrm{Sym}^2 A^*\otimes\langle J_B\rangle\). All these equations commute with the complex symplectic group on \(B\). Here one may first enlarge the problem by dropping every physical condition on the complementary four-space. The resulting space of solutions is a symplectic representation.

Filter this space by the successive extremal label projections of Memos 84–85. The shape \((7,4,3,2,2)\) is absent. The only possible symplectic highest weights of the successive projections on the other three shapes are \((10,0),(10,2),(10,4)\). Complete reducibility therefore allows just these highest weights in the whole kernel. Lower-weight projections can mix shapes. I include **all** shapes at each of the three highest weights in the test below.

Use a common symplectic basis on \(B\). The first weight is ten, the maximum over five labels and two doublet indices. Both copies of its positive spinor component are filled on every label and both copies of its negative component are empty. Removing this fixed determinant square leaves eight particles in the four flavours \(A\otimes\mathbf2\) at five label sites. Their respective untwisted shapes are \((4,4),(4,3,1),(4,2,2)\). In this exterior algebra impose label highest weight, the \(A\)-singlet condition and the second symplectic highest condition at weight \(b=0,2,4\). Raising towards the first symplectic coordinate already vanishes by saturation. The full sources are as follows.

| Second weight \(b\) | Shapes contributing one highest vector each | Joint columns |
|---:|---|---:|
| 0 | \((4,2,2)\), \((4,4)\) | 2 |
| 2 | \((4,3,1)\) | 1 |
| 4 | \((4,2,2)\) | 1 |

## Using the whole crossed label at an ordinary momentum point

Take a signed regular nine-leg rank-three configuration with two spinor rows. Take an orthogonal frame \(R_i\) in their five-dimensional residual quotient, with squared norms \(g_i=1,1,1,-1,-1\). It can be transported with the hard rows by rational orthogonal rotations. Choose four conserving normal-velocity rows and form the eight-by-nine matrix \(W\) of Memo 84. Evaluate the marked-minor label on auxiliary rows \(z_i=\sum_j T_{ji}R_j\). With the common determinant twist removed this is a polynomial \(F_\mu(T)\) of row degrees given by the untwisted shape. Its values are matrix coefficients in the polynomial label representation. In particular they contain the lower orthogonal components which the earlier extremal-weight screen could not test.

For a Fock highest vector \(h\) in the table, \(\Gamma(T)h\) has matrix entries equal to products of small minors of \(T\), one per occupied flavour. Recover the crossed Fock coefficient by the ordinary polynomial pairing
\[
       v_{\mu,h}=\left.F_\mu(\partial_T)\,\Gamma(T)h\right|_{T=0}.
\]
The pairing on matrix polynomials is invariant under the left and right unitary changes of basis with the usual conjugate acting on the dual. Hence its restriction to each irreducible matrix-coefficient space is the standard nondegenerate pairing up to a scalar. Equivalently \(\langle v_{\mu,h},\Gamma(T)h\rangle\) reproduces \(F_\mu(T)\) up to a constant. All fixtures and coefficients are algebraic, so the bilinear formula above is its rational-coordinate form. The replay verifies this last identity at three independently chosen matrices for each of the four columns. The respective constants for \((4,2,2)\) at \(b=0,4\), \((4,3,1)\), and \((4,4)\) are **4320, 720, 1152, 2880** at both primes and both ordinary configurations.

To evaluate the formula, homogeneous interpolation on each five-coordinate simplex recovers all 15,750, 12,250 or 4,900 polynomial coefficients for the three shapes. Multiplying by each monomial's exponent factorials gives the differential pairing. The marked eight-minor sum can be calculated as a nine-by-nine determinant by appending the marked quadratic times the signed cofactor of \(W\). Direct eight-minor evaluations check this identity. [Interpolation and exterior replay](cubic_label_apolarity.py), [determinant implementation](CubicLabelGrid.cs), [independent reconstruction check](cubic_apolarity_check.py).

## A single component of the primitive equation

Take the \(\Omega_u\) component that removes two particles with the same \(A\) index. Its only surviving spinor pairing is between the two active opposite \(B\) species. On the label covector coordinates this contracts a pair on label \(i\) with \(g_i^{-1}=g_i\) and the ordinary exterior sign. The two-column matrix at \(b=0\) has a minor **27584** modulo 65521; the one-column minors at \(b=2,4\) are **618, 6632**. At an independent ordinary point modulo 65537 the same row choices yield **57558, 1058, 29179**. Thus the entire simultaneous kernel is zero in characteristic zero. In particular the two possible \(b=0\) shapes cannot cancel. Since the fourth-order normal diagram \((2,2)\) is visible on two normal directions, the rank-six conclusion now holds on the native angular branch as well. [First joint rank](cubic-label-apolarity-65521-6479.json), [second joint rank](cubic-label-apolarity-65537-13357.json), [first explicit minors](cubic-apolarity-check-65521-6479.json), [second explicit minors](cubic-apolarity-check-65537-13357.json).

The complete lower graph forecast remains \(2.2660240342\times10^{15}\) worker-seconds. All rank-seven offers have actually been deleted from the schedule. The final rank-six rate equals the previous joint tariff and the arity cuts already covered the last eight cubic columns. The classical calibration coefficients, the matched one-loop input, the regulator/source comparison, and the normalized two-loop reading are still open. [Rank-six-only allocation](rank-six-complete-allocation.json).
