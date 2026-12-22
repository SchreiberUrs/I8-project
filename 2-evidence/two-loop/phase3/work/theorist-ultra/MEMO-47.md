# The first response to a fixed quadratic symplectic shear detects the obstruction

20 November 2026, UTC. A normalized strict test is already visible in the **first derivative** away from the ten-Killing locus of Memos 44–45. One fixed cubic Hamiltonian suffices on formal jets. A second, independently constructed rule takes the first response of actual finite Fourier backgrounds. These are two exact classical calculations of the transverse response. The matched quantum coefficient of this response remains unknown.

## A single soft direction of exactly cubic degree

Use the full regular mixed-Hessian slice of Memo 44 as the initial two-form \(V\). Keep the same constant symplectic bracket, take \(w=(1,1,1,1)\), and set \(v=(w_2,w_3,-w_0,-w_1)\). The cubic Hamiltonian \(H=(w\cdot y)^3/6\) generates
\[
 Z=v(w\cdot y)^2/2,\qquad
 \phi_t(y)=y+t\,v(w\cdot y)^2/2 .
\]
The explicit flow follows from \(w(v)=0\). Vary the neutral two-form by \(V_t=\phi_t^*V\), holding the flat metric and hard data fixed. The direct-sum bracket remains preserved and the separate two block brackets need only hold at \(t=0\).

At the origin the order-\(d\) jet of \(\dot V=\mathcal L_ZV\) involves only the order-\((d-1)\) jet of \(V\). For a component \(V_{ab}\) the two contributions are the directional derivative with coefficient \((w\cdot y)^2/2\), and \((w\cdot y)[w_a(\iota_vV)_b-w_b(\iota_vV)_a]\). Differentiate each released binary and the independently sewn source by marking one of its eight two-form factors. This is an ordinary first derivative, with one insertion per term.

A rational covector on **268** such first derivatives, all with the same \(w\), gives one on the source and satisfies the full 376-column comparison. The 300 integer base samples use the explicit mixed-Hessian recursion. An a priori 43-bit bound controls the marked rows. The exact solve has a 1,970-digit common denominator. For the first sample the marked independent source80 is \(-864\). The left minus right side of Memo 44's unperturbed raw relation becomes \(536299053745331304\) in its saved integer units. This exhibits an actual direction in which that universal relation ceases to hold.

Hamiltonians of degree at most two generate affine symplectic transformations. They carry both Poisson conditions to another constant pencil and carry translations of regular base jets within the same locus. Memo 44's common relation therefore holds along every such variation. Cubic is the **least Hamiltonian degree** that can yield a normalized first derivative by this construction.

Equivalently put one marked Fourier Hamiltonian \(E^{\sigma w}\) into the background variation. Its vector field is \(\sigma v\exp(\sigma w\cdot y)\). The coefficient of \(\sigma^3\) is the fixed quadratic vector field above. Through the required tensor jets the dependence of this first response on \(\sigma\) at the origin is polynomial of degree at most eight. The constant, affine and linear-translation contributions to the shared obstruction relation vanish as just proved. This is a soft expansion of the classical local row; a stationary or integrated quantum amplitude requires its own treatment of propagator poles and infrared limits.

[Fixed-cubic jet and rational replay](fixed_cubic_shear.py), [exact derivative covector](rank-one-cubic-fixed-exact.json), SHA-256 739b838bd707fd29e6136f979dbe72c29c5e7dd0408070c6493ee18f23afeca9.

## A first derivative on finite Fourier backgrounds

Let \(a_0,a_1\) be single exponentials with coefficients on the first symplectic plane and \(b_0,b_1,b_2\) such exponentials on the second. Introduce \(T=b_0+b_1+b_2\),
\[
 S=a_0+a_1+\gamma a_1T,\qquad
 f=S,\qquad g=T+\lambda S T^2 .
\]
Initially both block Poisson brackets of \(f,g\) vanish. On the first plane \(T\) is constant; on the second, the differential of \(S\) is proportional to \(dT\). The final change of \(g\) preserves both statements. Apply the common toric shear of Memo 46. The generating frequencies have nonnegative integer shear powers, so all resulting scalar functions are finite exponential polynomials for every shear amplitude. Extract the coefficient linear in that amplitude. In each constituent there is exactly one shifted neutral wave. The initial data, incidence and area multipliers vary in the deterministic integer ensemble specified in the replay.

I computed 360 complete signed first-response rows. Fourteen approximately 19-bit primes give a 266-bit reconstruction modulus, exceeding twice the analytic integer bound. The independent prime-1009 matrix and the cubic–quintic source agree. The exact comparison on all 376 columns yields a first-response rule supported on **268 finite backgrounds**, with a 5,832-digit denominator. These rows evaluate the local coefficient at the origin. Their full decomposition by conserved base-frequency margins and regular centering has not been priced. Memo 46 supplies the separate fully centered quadratic-margin rule.

[Finite first-response replay](finite_first_exact.py), [rational coefficients](finite-first-variation-exact.json), SHA-256 3486778ecd1209800fd1b599318b5769ac87a026b948883ef5acdb34063b5906. The [reconstructed integer table](finite-first-variation-integers.npz) has SHA-256 e370c0cfaaa8ec0eff6d0817fa23fe94ecb3b06c6fd1215892659783a4a4427d.
