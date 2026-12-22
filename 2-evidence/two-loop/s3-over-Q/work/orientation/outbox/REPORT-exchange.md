# Exact charged exchange for the canonical theta sum

**proved** — For each released shape \(s\in\{166,256,346,355,445\}\), row \(r=0,\ldots,261\) and horizontal axis \(i=1,\ldots,4\), the signed rational sum specified by package v1.1 satisfies
$$
 X_{s,2}(r,i)=-X_{s,1}(r,i).
$$
The result holds before the package adds the four axes. With \(X_{s,o}(r)=\sum_i X_{s,o}(r,i)\), the released odd observable is exactly \((X_{s,2}-X_{s,1})/8=X_{s,2}/4\). The proof pairs colored graphs on their actual placement orbits, including graphs whose charged exchange changes the canonical representative. It uses the released inputs and source, independently of the S3 output. Reduction gives the same identity at the package primes for completed sums. **open** — A characteristic-zero coefficient \(c\) in the projected class equation still requires separate proof.

## 1. The rational weight and the raw exchange

**checked** — Number the paths \(a=0,1,2\), orient each from the first hub to the second, and write \(L_a\) for its length, \(m_a=L_a-1\) for its number of interiors. There are 13 edges and ten interior slots. A placement \(p\) assigns the ten distinct leg labels to the ordered slots. A coloring \(t=(H_1,H_2,\mathrm{kinds})\) from \(\mathtt{valid\_patterns}\) has seven BF vertices and five J vertices. Exactly one BF vertex has an external vector. The package selects that position with \(\mathtt{patterns}\), at label 8 for orientation 1 and label 9 for orientation 2. At each axis and row its scalar weight is
$$
 W_o(p,t)=\sigma(t)\,\chi\,D(p)\,I_p[N_o(p,t)],\qquad
 \chi=(-1)^{m_1},\qquad
 D(p)=\det\big[v_a\otimes k_\ell\big]_{(a,j),\ell=p_{aj}} .
$$
Here the row blocks are in path order, \(v_0=(-2,1), v_1=(1,-2), v_2=(1,1)\), and the ten columns are in two blocks of five. Section 2 gives the rational functional \(I_p\) whose reduction the package computes. The four axes occupy separate entries until the final reshape and sum in \(\mathtt{s3\_placement}\). [Placement, signs, weights and sums](../../strategy/agent-B/stages/package-v1.1/i8theta.py)

**proved** — Write \(H=\sum_{\ell<8}k_\ell\), a horizontal covector, and \(z=dz\). The charged momenta are \(z,-H-z\). Define \(g\) on covectors by fixing the horizontal space and sending \(z\mapsto-H-z\). It is an involution of determinant \(-1\). Its dual inverse preserves pairings and takes the incoming vector \(e_i\) to \(e_i-H_i\partial_z\), exactly the vector of orientation 2. The two horizontal potential representatives \(dx^i\) are fixed, as are the eight neutral momenta and neutral potentials. Thus applying \(g\) to the raw packet at fixed positions gives the packet for the exchanged placement \(\tau p\), where \(\tau=(8\,9)\), with the same coloring and axis. The external vector stays at the same physical slot.

**proved** — For fixed scalar integration variables, every incoming momentum is a scalar linear combination of the external covectors. A BF tensor on vector, vector, covector slots is the natural expression
$$
 B(u,v;p,\alpha)=p(u)\alpha(v)-p(v)\alpha(u),
$$
where \(p\) is incoming on the covector leg. An internal mixed edge contracts a vector and covector by evaluation. Neither operation introduces a determinant. A J tensor is the five-covector determinant
$$
 J(\alpha_1,\alpha_2,\alpha_3)
 =\det(\alpha_1,p_2,\alpha_2,p_3,\alpha_3)
$$
with momenta incoming. Each J contributes \(\det g=-1\). The internal basis changes cancel across every mixed edge. The five J's therefore give a factor \(-1\) on \(N\). The two blocks of \(D\) each transform by \(g\), giving \((\det g)^2=+1\). The coloring and \(\chi\) are fixed. Linearity of \(I\), or the pointwise construction below, gives \(W_2(\tau p,t)=-W_1(p,t)\) whenever both are evaluated in these raw presentations. [Tensor assembly in chain, hub and numerators](../../strategy/agent-B/stages/package-v1.1/theta_kernel.c)

## 2. Why the implemented moments respect the graph maps

**proved** — For each path let \(\lambda_{ae}\) be its \(L_a\) segment fractions summing to one, with the unnormalized ordered-simplex measure of total mass \(1/m_a!\). Let \(x=(x_0,x_1,x_2)\) have symmetric Dirichlet parameters \((1/2,1/2,1/2)\), independently of the three path integrations. Set
$$
 S_{ae}=\sum_{j<e} k_{p_{aj}},\quad P_a=S_{a,m_a},\quad
 b_a=\sum_{e=0}^{m_a}\lambda_{ae} S_{ae},\quad
 y_a=x_a\sum_b b_b-b_a,\quad q_{ae}=y_a+S_{ae}.
$$
The \(q\)'s are directed path currents. The functional evaluates \(N\) at these offsets \(y\), integrates the three path simplices, and averages over \(x\) with weight \(\frac14\prod_a x_a^{5-m_a}\).

**proved** — To identify this functional with the source, write \(\kappa!=\prod_d\kappa_d!\). The integral of \(b_a^\kappa\) is \(\kappa!/(m_a+|\kappa|)!\) times the coefficient of \(t^\kappa\) in \(\prod_e(1-t\cdot S_{ae})^{-1}\). This follows by expanding in the segment fractions and using their simplex monomial integrals. The \(e=0\) factor is one. On adding a prefix \(S\), the generating coefficients satisfy \(G^{new}_\kappa=G^{old}_\kappa+\sum_d S_d G^{new}_{\kappa-e_d}\), with negative indices zero. The ascending degree loop and factorial multiplication in \(\mathtt{path\_moments}\) implement exactly this recursion. In \(\mathtt{tr\_rec}\) the multinomial expansion of each \(y_{ad}^{\,n}\) assigns exponents to the three \(b\)'s, using \(x_a-1\) for \(b_a\) and \(x_a\) for the others. In \(\mathtt{x\_table}\) the binomial expansion of \(x_a-1\) and the factor \(\prod_a(1/2)_{t_a}/(3/2)_{\sum t_a}\) are precisely those Dirichlet moments. This also handles a path with zero interior slots.

**proved** — All terms needed by the kernel lie within its degree-eight table. With \(h\) J hubs, the interior J's supply at most \(5-h\) powers of offsets, the unique external-vector BF at most one, the BF hubs at most \(2-h\), and the J hubs at most \(2h\). Interior BF vertices with an external covector contribute momentum of that fixed external leg. The total bound is eight. All \(m_a\le5\) and \(5-m_a\ge0\). Thus the moment formulas are rational without endpoint regularization, and the factorial and Pochhammer denominators are units at the specified package primes. The polynomial identities lift directly to \(\mathbb Q\). [Python moment tables](../../strategy/agent-B/stages/package-v1.1/i8theta.py) · [Multinomial transport and contraction](../../strategy/agent-B/stages/package-v1.1/theta_kernel.c)

## 3. Re-presentation of a colored graph

**proved** — The generators used by \(\mathtt{orbit}\) are simultaneous reversal \(R\) of the three paths and, when two adjacent lengths are equal, their transposition \(S\). Under \(R\) swap the hubs, reverse the interior lists, and exchange Sp and Sm. Under \(S\) permute the path lists and relabel the distinguished covector path of each BF hub. These maps preserve the endpoint test of \(\mathtt{valid\_patterns}\) and carry the unique external-vector slot with the coloring. Each is its own inverse.

**proved** — Under \(R\), reverse the segment fractions inside each path. At corresponding edges \(e'=m_a-e\) the new prefix is \(S'_{a,e'}=P_a-S_{ae}\), hence \(b'_a=P_a-b_a\). Total momentum conservation gives \(\sum_aP_a=0\), so \(y'_a=-P_a-y_a\) and \(q'_{a,e'}=-q_{ae}\). Reversing the direction assigned to the edge leaves its momentum incoming at the corresponding vertex unchanged. This includes the hub arguments \(-y_a\) and \(y_a+P_a\) used by the C routine. The segment reversal preserves the scalar simplex integration (absolute Jacobian one). Under \(S\) permute the \(x_a\)'s and the path simplices together. The currents relabel and both paths have the same exponent \(5-m_a\). The Dirichlet and simplex measures are invariant. In both cases the package's separate chart factor \((-1)^{m_1}\) stays fixed, since the lengths in the three slots stay fixed. There is no second oriented chart factor in its scalar moment table.

**proved** — Fix a generator and let \(\pi_E\) be the induced permutation from the old ordered edge set to the new one. Let \(h_B\) be the product of a minus for every two-internal-vector BF vertex whose increasing edge pair becomes decreasing. The word in \(\mathtt{sigma}\) consists of six ordered pairs of internal vector edges, then the singleton internal vector at the external-vector BF vertex. Applying \(\pi_E\) to all entries supplies \(\operatorname{sgn}(\pi_E)\). Restoring the increasing order inside each pair supplies \(h_B\), reordering the length-two blocks costs \(+1\), and the singleton stays last. Thus \(\sigma(t')=\operatorname{sgn}(\pi_E)h_B\sigma(t)\).

**proved** — The numerator supplies exactly the other \(h_B\). The BF tensor is antisymmetric in its two vector slots, which the hub and interior rules index in increasing edge order. At Sp/Sm the internal vector remains the first vector argument and the external vector the second. The code transposes the matrix when its left end changes species. This just changes the order of its two internal edge indices. A J vertex is symmetric in its three complete covector legs with incoming momenta summing to zero. For the displayed determinant, swapping legs 2 and 3 exchanges two length-two blocks. Swapping legs 1 and 2 uses \(p_1=-p_2-p_3\). The \(p_3\) term repeats a column, and the minus of the \(p_2\) term cancels the exchange of \(\alpha_1,\alpha_2\). These transpositions generate all leg permutations. In \(\mathtt{chain}\) a reversal also reverses the order of the matrices and exchanges their free end indices. The resulting path transposes are absorbed by the interchanged hubs in the scalar contraction. Therefore \(I_{p'}[N_o(p',t')]=h_B I_p[N_o(p,t)]\), as a signed identity including vanishing weights. Combining it with the Wick word leaves the single parity \(\operatorname{sgn}(\pi_E)\). [Wick sorter and orbit generators](../../strategy/agent-B/stages/package-v1.1/i8theta.py) · [Implemented local tensors and contractions](../../strategy/agent-B/stages/package-v1.1/theta_kernel.c)

**proved** — The determinant \(D\) supplies the same edge parity for each generator.

| Generator | Edge permutation sign | Factor on \(D\) |
|---|---|---|
| Reverse all paths | \((-1)^{\sum_a\binom{L_a}{2}}\) | Reversing the interior rows gives \((-1)^{\sum_a\binom{m_a}{2}}\). The exponent difference is \(\sum_a m_a=10\). |
| Exchange equal paths, each of length \(L=m+1\) | \((-1)^{L^2}\) | Exchanging the interior row blocks gives \((-1)^{m^2}\). The map exchanging the two corresponding \(v_a\)'s and fixing the third has determinant \(-1\) on their plane, since they sum to zero and any two are independent. It acts on five coordinate copies, giving \((-1)^5\). Thus \((-1)^{m^2+5}=(-1)^{L^2}\). |

**proved** — It follows that \(W_o(p',t')=W_o(p,t)\) for either generator, for each row and axis and both external orientations. This proves the presentation independence needed in the first orientation report.

## 4. Canonical representatives and completed sums

**proved** — The permutation of labels \(\tau\) commutes with both generators acting on slots. It therefore induces an involution on placement orbits. In the source, \(\mathtt{assignments}\) first sorts the labels within each path to check the support of \(D\). A within-path reorder permutes determinant rows, so it preserves the zero test. The preceding determinant identities show that \(\tau\), \(R\), and \(S\) preserve that test as well. A determinant that vanishes only on reduction gives a zero weight in that field. Ordered permutations within each assignment are split by \(\mathtt{islice}\) into disjoint chunks and \(\mathtt{canonical}\) selects the least flattened orbit entry. Each canonical placement therefore occurs once in the completed enumerator. For these shapes the placement action is free. A nontrivial reversal reverses some path with at least two distinct labels, and an equal-path swap, possibly with reversal, exchanges disjoint nonempty label sets.

**proved** — Pair \((p,t)\) with the placement \(\mathrm{can}(\tau p)\), transporting its coloring by the orbit element taking \(\tau p\) to that representative. The external vector is now at label 9. The inverse is obtained by the same charged exchange in orientation 2. Section 1 gives the minus at \(\tau p\). Section 3 preserves the weight through recanonicalization. Summation proves the claimed identity for each fixed \(s,r,i\). Partners can lie in different work units. Running orientation 2 alone leaves its partner's output slot at the software default zero. The proven identity reconstructs the mathematical orientation-1 sum from the completed orientation-2 sum.

**checked** — A separate exact replay evaluated the source sorter on all 40 valid colorings of each shape and both generators where present (320 generator/coloring combinations). It also evaluated rational currents at asymmetric segment fractions on all five shapes. A nonzero 355 placement illustrates why quotienting matters. The canonical placement \(((0,2),(8,1,4,5),(9,3,6,7))\) has \(D=-243\). Its raw charged exchange still has \(D=-243\). To regain canonical form the package exchanges its equal paths, giving \(((0,2),(8,3,6,7),(9,1,4,5))\), now with \(D=+243\). The Wick and numerator factors of §3 compensate this last sign. All controls passed on one core at niceness 19. Reproduce from the orientation folder with `nice -n 19 taskset -c 0 python3 -IB check_exchange.py`. [Exact exchange checks](../check_exchange.py)

**proved** — Applying the same linear detector projection to both orientations preserves the identity. Consequently a separate proof of the projected equation from exact orientation-2 data suffices for the two-orientation odd observable after the factor \(1/4\). **open** — The exchange law supplies neither a rational-reconstruction bound nor a physical normalization of the marked CJS insertion.

**checked** — SHA-256 of the inspected v1.1 inputs follows.

| File | SHA-256 |
|---|---|
| `i8theta.py` | `595e77ebff6f67ea12efcec28467517e138ce7ca6feb5826eeced2302fa85293` |
| `theta_kernel.c` | `0d7785a126748c33f24c1af6b818177bbeaebb5e94cc2754bf86e39da4141e87` |
| `released_tests.npy` | `b0ecf148608f60e0f46c544d3cccb39b337e54c355e6c7f11f1074f5b330eefc` |
