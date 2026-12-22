# Two independent horizontal Poisson conditions preclude a normalized detector

20 November 2026, UTC. There is a sharp limit to Memo 42's construction. One nondegenerate constant horizontal bivector can annihilate the neutral Clebsch two-form while retaining a normalized classical detector. Requiring *two independent* such bivectors to annihilate it forces a common rational relation between the source and the comparison columns. This holds even if the two bivectors and the scalar potentials vary between readings. The relation is proved on complete formal jets. On finite positive Fourier backgrounds the constant-spinor Killing equation for such a bivector requires precisely this annihilation, since its scalar pairing with the two-form has no constant Fourier term. Other kinds of Killing spinors and other detector constructions are outside this result.

## Complementary simple bivectors

First suppose the Pfaffian on the two-dimensional pencil has distinct roots over the complex numbers. Its simple generators then have complementary supports. Choose coordinates \(A=(x_0,x_2)\), \(B=(x_1,x_3)\) on these two planes. The conditions say that \(V=df\wedge dg\) is purely mixed. Since \(V\) is closed, its mixed components are \(V_{ab}=\partial_a\partial_b F\) for a single formal scalar \(F\), with \(a\in A,b\in B\). This follows by the formal Poincaré lemma in each block, or by the symmetry of its differentiated components. Decomposability gives
\[
           F_{01}F_{23}-F_{03}F_{21}=0 .
\]
At a regular point the two block changes of basis set \(F_{01}=1\) and the other three mixed second derivatives to zero. Higher mixed derivatives with both a 2 and a 3 index are uniquely determined by differentiating this determinant, in ascending derivative order. All remaining mixed derivatives through order eight are free. There are 193 variables of positive excess weight, where excess means derivative order minus two.

Every binary or sewn-source term has eight \(F\) factors before this substitution and seven four-determinants. It carries seven indices of each of \(0,1,2,3\) and total excess twelve. After setting \(F_{01}=1\), the substitution preserves total excess, the counts of indices 2 and 3, and the difference between counts of 0 and 1. Thus its restriction is a coordinate polynomial on those 193 variables supported on monomials of weights \((12,7,7,0)\). Counting these monomials gives **16,588**. This is only a containing space, which suffices for the identity.

Group monomials by the set of variables present. There are 15,976 supports, and the largest group has five monomials. For a support of size \(k\) assign its variables successive distinct primes \(p_i\), and at node \(j\) give them the values \(p_i^j\), setting all other variables to zero. Take \(j=0,\ldots,m-1\) for a group of size \(m\). Ordered by support inclusion, the evaluation matrix is block triangular. The diagonal blocks are Vandermonde matrices on distinct integers by unique factorization. These 16,588 exact evaluations therefore establish polynomial identities on the whole regular locus.

## The rational column relation

On a separate 240 randomly seeded regular-slice sample plus the 42 released auxiliary comparison rows, obtain a 195-column rational expression for the final source80 column. On the raw binary it uses 528 nonzero coefficients. Its denominator has 15 digits. Verify it on each of the 42 auxiliary rows and then on **all 16,588 unisolvent sites**, using the independent cubic–quintic source contraction. The verification also streams every one of the 788 raw integer values per site into its hash. For 12,284 rows the graph-specific absolute term-sum bound fits exact binary64 integer arithmetic; for the remainder bounded CRT reconstructs the integers before checking the relation. The complete polynomial check took 865 seconds.

Both the source and binary columns transform by the same seventh determinant character. Thus the relation survives every change of coordinates, even between readings. If the rank-one mixed Hessian vanishes at the chosen origin, apply the identity at a generic formal translate and specialize back. An identically zero mixed Hessian has zero rows. Consequently the same rational relation holds on the whole distinct-root locus.

[Exact relation](double-poisson-obstruction.json), SHA-256 bb6600c579e372bc4dd60ed187ac60175d591f7c9dc0fb7b5650be0fa2a4c91f. [Complete verification receipt](double-poisson-unisolvent-certificate.json), SHA-256 e615ba0745379548cd9e4523fdafc8b58fca4d36b5fd82b42e901dd757c1af37. The independent raw row stream is 534d9f9f87fd8f165215e92a2f1e77b5acc7186006bf9949360cf889c4e6f086. [Unisolvent nodes](double_poisson_unisolvent.py), [differentiated determinant and bound](double_poisson_slice.py), [solve and replay](double_poisson_obstruction.py). Run the latter with arguments "solve 240" or "verify".

## The tangent and contained pencils

If the Pfaffian has a double root and is not identically zero, choose a simple generator \(L=e_0\wedge e_1\) and, by a linear basis change and adding a multiple of \(L\), take the other generator \(K=e_0\wedge e_2+e_1\wedge e_3\). Indeed \(L\wedge K=0\) removes the complementary block and the nonzero Pfaffian makes the crossed block invertible. A deformation to the complementary case is spanned by \(L\) and
\[
 (e_0+t e_3)\wedge(e_1-t e_2)=L-tK+t^2 e_2\wedge e_3 .
\]
It remains to lift the *fields*, since degeneration of the pencil alone does not prove a jet identity.

Write \(a=(x_0,x_1)\) and \(b=(x_2,x_3)\). At a generic point where a potential has nonzero \(a\)-gradient, call that potential \(f\). The first Poisson condition gives \(g=G(f,b)\). At rank two one component of \(G_b\) is nonzero; assume it is \(G_{b_1}\), after a block-coordinate choice. The second deformed condition is the nonsingular first-order equation
\[
  G_{b_0} f_{a_0}+G_{b_1}f_{a_1}
       -t\,(G_{b_1}f_{b_0}-G_{b_0}f_{b_1})=0 ,
\]
where the derivatives of \(G\) hold its first argument fixed. Keep \(f\)'s original Cauchy data on \(a_1=0\). Successive Taylor coefficients in \(a_1\) solve the equation uniquely over formal series in \(t\), since the coefficient of \(f_{a_1}\) is a unit. At \(t=0\) uniqueness gives the original pair. The regular-pencil identity therefore specializes to the tangent pencil. If both potentials are independent of \(a\), the entire endpoint rows vanish by dimension.

Finally, if the Pfaffian vanishes identically on the pencil, its two simple generators share a direction. Choose \(e_0\wedge e_1,e_0\wedge e_2\). If either potential depends on \(x_0\), the two equations imply that the \(1,2\) Plücker component of \(df\wedge dg\) also vanishes, by multiplying it by the nonzero zeroth-direction derivative in the formal domain. Then \(V\) has the common factor \(dx_3\). If both potentials are independent of \(x_0\), all forms lie in a fixed three-space. In both cases \(V\wedge\partial^r V=0\), and the independent source pairing of two differentiated forms vanishes as well. The full raw row is zero. These cases complete the pencil classification.

This rules out a strictly calibrated Clebsch row obtained by increasing the number of independent horizontal Poisson conditions to two. It does not assign a value to the quantum anomaly. I am now pursuing cheaper finite spectra on the surviving one-bracket locus.
