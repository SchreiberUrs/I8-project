# A single algebraic projector for every nonzero slope power

At a last theta-edge collapse let \(z\) lie in the real chamber \(0<z<1\). The signed orbit multiplier of the strategy is
\[
 A_m(z)=\tfrac16\{z^m+z^{-m}+(1-z)^m+(1-z)^{-m}
                  -(z/(z-1))^m-((z-1)/z)^m\}.
\]
It satisfies \(A_m=A_{-m}\). Continue this **rational expression** from the chamber. On such rational multipliers put
\[
 L(f)=\tfrac12\{\operatorname{CT}_{z=0} f+
                    \operatorname{CT}_{w=0} f(1/w)\}.
\]
Then \(L(1)=1,\ L(A_0)=1/3,\ L(A_m)=0\) for every nonzero integer \(m\). In fact for \(m>0\) the six unsigned power expressions before applying their displayed signs have constants \((0,0,1,1,0,1)\) at zero and \((0,0,1,0,1,1)\) at infinity. Their signed sums are \(+1\) and \(-1\). The same proof covers all negative powers by the orbit symmetry. Thus the surviving geometric coefficient is independent of a power cutoff.

For \(p=z(1-z)\) an explicit Laurent formula is
\[
 L\!\left(\sum b_k p^k\right)=b_0+
                   \tfrac14\sum_{j\ge1}\binom{2j}{j} b_{-j}.
\]
Positive powers of \(p\) have zero constant at both ends. The constant of \(p^{-j}\) at zero is \(\binom{2j-1}{j}\), and at infinity is zero. If \(|m|\le M\), \(p^M A_m\) is a polynomial of degree at most \(M+\lfloor M/2\rfloor\); this follows directly by pairing \(z,1-z\) in the orbit. Pick that degree plus one distinct rational \(p_i=z_i(1-z_i)\) with \(0<z_i<1/2\). If \(\ell_i\) is the Lagrange polynomial for \(p_i\), the real-phase weight at \(z_i\) is \(p_i^M L(p^{-M}\ell_i(p))\). These weights sum to one and implement the same contraction on the full finite jet for any prescribed bound. No matrix rank search is needed. One may still use a smaller set adapted just to the orbit multipliers.

Only the *collapsed rational multipliers* were continued in the proof. One must not substitute a different real ordering at infinity, where the physical sign chamber changes, or apply an unprescribed analytic continuation to the full two-loop effective action. For that action the finite real-phase weights above give the needed interpretation. Exact replay slope_projection.py verifies all orbit moments and all underlying Laurent monomials through \(M=12\), and the earlier three-node check. SHA-256 8197520e9467d94b10a6dd9e617a58217bfc2ae8e2fda719d1e622b55c1b877f.
