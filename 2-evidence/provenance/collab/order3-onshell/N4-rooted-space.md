# Nine-leg joint symbols with one marked leg

Let \(L=\mathbb Q^5\) with its volume, \(R=\operatorname{Sym}(L^*)\), \(\mathfrak m=(h)\), \(E=\ker(R\otimes L^*\xrightarrow{h}R)\), \(O=(R\otimes L)/Rh\), and \(P=\mathfrak m E\oplus\mathfrak m^2 O\). Form legs are even and vector legs odd in the suspended symbol. In the product on nine independent momenta quotient by \(\sum h_i=0\). The joint space \(J_\bullet\) is the kernel of all ten diagonal charges \(q_b\), \(b\in\Lambda^2 L\), at physical degree 17, in the \(SL(L)\)-invariants with graded permutation invariance on the **eight incoming labels**. No condition on the section or plane is imposed. A component with \(b_f\) form legs has momentum degree \((43+b_f)/2\). On a leg the two charge blocks are \(v\mapsto\mathrm{vol}(h,b,v,-)\) and \(\alpha\mapsto\iota_\alpha b\bmod h\), with the common Clifford units and Koszul tensor signs of H6. Their anticommutator on the product is a total momentum.

### Dimension over the rationals

The invariant functor of the finite label group is exact. In the proof of H6, the legwise quasi-isomorphisms, momentum Koszul filtrations, normal Plücker Koszul comparison and parabolic shear complex are formed on labelled tensors. Restrict the action to \(S_8\) *before* taking invariants. On the line-bundle-first page of the H6 charge complex on \(\mathbb P^9\), write \(C\) for the graded one-leg character. Replace \(h_9(C)\) by \(C\,h_8(C)\), with the exterior sign for vectors and the same five momentum Koszul factors. The seven upper-row dimensions from total degree \(-1\) down are
\[
  92114,\quad256724,\quad316352,\quad219266,\quad89885,\quad20596,\quad2043 .
\]
Their alternating sum starting with plus is 3808. Only the row-zero kernel \(J_\bullet\) also contributes to the truncation; all possible higher arrows involving the upper row cancel internally there. Thus \(\dim J_\bullet=3808+\chi_{\le0}\). The replay evaluates the exact supercycle recurrence on the order-31 torus, using nine split primes and CRT. The Weyl filter and total-exponent bound hold for **ordered** nine-leg monomials as well, so distinguishing a slot introduces no new alias. The CRT bound in the H6 audit already bounds the entire ordered tensor space. [Marked character replay](rooted_character.py) · [Prime list, rows and summands](rooted-character.json) · [Line-bundle and CRT derivation](../audit-order3/AUDIT-H6-H3.md)

For the other filtration use the same one-leg homology, the odd plane ideal \(I^3\) and the even 14-dimensional soft module \(S\). The shear on its dual is \(M\mapsto M+BA\) for a traceless transverse \(A\). For \(j\) hard and \(s=9-j\) soft labels the marked hard case uses \(I^3\otimes\Lambda^{j-1}I^3\) and \({\rm Sym}^s S\); the marked soft case uses \(\Lambda^j I^3\) and \(S\otimes{\rm Sym}^{s-1}S\). Omit the latter when \(s=0\). Divide by the two regular plane sums for \(j\ge2\) using their Koszul numerator. The central determinant weights and the three normal generators are unchanged: \(t=(13+\ell+5j)/2,\ k=3(3-\ell-j)/2\). At shear degree \(p\), take \(d=s-k+p\) copies of \(A\), \(k-p\) mixed rows, and \(p\) exterior rows \(\Theta\). A marked soft slot distinguishes either an \(A'\) or a mixed \(M'\). Use \(\partial M=\Theta A,\ \partial M'=\Theta A'\). For \(j=0,1\) the plane Koszul degrees give \(k=24-3e,\ e\le2\), and \(k=21-3e,\ e\le1\); both exceed \(s+6\). There is no missing exceptional term.

| Total degree | −4 | −3 | −2 | −1 | 0 | +1 |
|---|---:|---:|---:|---:|---:|---:|
| Raw multiplicity |16|165|423|418|177|28|

The following table gives all the nonempty target multiplicities at total degree \(+1\). Each witness is a contraction of three-row transverse determinants and traces with invariant epsilon contractions of plane indices, leaving highest-weight \(w\). Differentiate its polynomial with the exterior sign for the earlier \(\Theta\)'s. Evaluation modulo 1009 at the recorded rationally liftable points certifies the ranks below. The characteristic-zero character gives precisely these target dimensions, so the indicated maps are onto over \(\mathbb Q\).

| Mark | \(k,p,d,w\) at source | Target rank | Hard multiplicity |
|---|---|---:|---:|
| hard | 6,5,4,0 | 1 | 2 |
| hard | 6,4,4,2 | 3 | 2 |
| soft | 6,4,4,2 | 12 | 1 |
| hard | 3,2,5,1 | 2 | 1 |
| hard | 3,2,5,3 | 2 | 2 |
| soft | 3,2,5,3 | 2 | 1 |

These 28 pivots exhaust **every** degree-one target, including the marked soft lifts. On later pages a zero-to-one differential therefore has zero target. Internal differentials below the cutoff cancel in the signed sum. Applying this observation first to filtered bundles and then to hypercohomology gives an equality,
\[
 \dim J_\bullet=3808+16-165+423-418+177-28=\mathbf{3813}.
\]
Averaging the mark is an exact projection onto \(J=J_\bullet^{S_9}\) of dimension 430 by H6. The kernel of that average has dimension 3383. The marked positive *slot* here belongs to \(P\); the earlier H6 calculation with an affine-defect marker in the quotient by positives measures a different module. [Shear replay](shear_ranks.py) · [Highest-weight witnesses and pivots](rooted-shear.json) · [Positive universal-charge and shear comparisons, H6 §3](../certificates/order3-H6/H6.md)

### A finite exact spanning formula

Here is a (large, redundant) construction of spanning tensors for the full 3813, including classes outside the image of ten-charge volumes. It avoids making the stronger assumption that a choice of positive preimage words suffices. For each ordered block of odd \(b_f\) form slots take its required total momentum degree \(D\). In every form slot start with \(\iota_{h_i}F_i\) for an antisymmetric constant two-index generator and attach at least one further \(h_i\). In each vector slot start with a constant vector and attach at least two \(h_i\)'s, reducing modulo \(h_i\). Distribute all remaining momentum indices up to degree \(D\) in every possible way. Contract the constant indices with every complete product of Kronecker contractions and the two oriented five-volumes. Equivalently apply this rule to the multilinear polarized coefficient tensors of the generators and their symmetric momentum factors. Apply signed \(S_8\) averaging on the input slots, taking a representative for each input type and each root type. Include the corresponding permuted blocks in the output of this average. Denote the resulting finite list of **tensor polynomials** by \(B_\mu\).

Exactness of invariants of \(SL_5\) in each finite homogeneous degree, the first fundamental theorem for \(SL_5\) on mixed tensors, the Koszul generators of \(E\), and right exactness of taking the conservation quotient show this list spans the entire invariant positive weight space before jointness. For polynomial comparison, eliminate \(h_9=-\sum_{1}^{8}h_i\), evaluate vector factors by \(x_i=\iota_{h_i}b_i\) with arbitrary antisymmetric \(b_i\), and pair covector factors with arbitrary vectors. Take all coefficients in the independent indeterminates. These testers detect the tensor for nonzero momenta, and conserved positive-to-full injection and torsion freeness detect it globally (H3–H4). This defines a finite integer coefficient matrix \(B\) after clearing common denominators. Apply the same procedure to all \(q_{e_a\wedge e_b}B_\mu\), stack the resulting ten coefficient matrices, and call this \(A\). Use the same column scalings in both matrices.

For a closed formula requiring no selected test directions or charge-image conjecture, let \(s\) be the vanishing order at \(t=0\) of \(f(t)=\det(tI+A^tA)\), over the rationals. For every \(\mu\) take the following rational linear combination of the tensor polynomials:
\[
 \sum_\nu B_\nu\,
 \frac{[t^s]\bigl(t\,{\rm adj}(tI+A^tA)\bigr)_{\nu\mu}}
      {[t^s] f(t)} .
\]
Indeed \(t(tI+A^tA)^{-1}\) tends to the projector onto \(\ker A\) under the auxiliary positive definite rational coordinate inner product. Hence these columns span \(B(\ker A)=J_\bullet\). Keeping the lexicographically first independent tensor columns gives a 3813-element basis. This is an explicit combinatorial spanning formula; the full determinant and 3813 expanded basis columns have not been materialized. The dimension certificate above is independent of this formula. The much smaller cyclic subspace has 430 already evaluated basis tensors. For the charged-root tests we also evaluate explicit marked ten-charge volumes, independently of the source. [Cyclic spanning and lift certificates](../certificates/order3-H6/H6.md) · [Marked word construction](marked_parents.py)

