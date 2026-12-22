# Verification of L7: charged exchange over the rationals

**Proved.** For every released shape \(s\), row \(r\) and horizontal axis \(i\), the frozen v1.1 rational weights satisfy \(X_{s,2}(r,i)=-X_{s,1}(r,i)\) after pairing the colored placement orbits. Thus \((X_2-X_1)/8=X_2/4\) after the axis and shape sums. This supplies L7 for the two-orientation corollary of the proof-over-Q draft.

**Checked.** Exactly 6,912 of the 967,680 canonical placements require a change of representative after charged exchange. All 6,912 occur in shape 355. Independent evaluations of both integrated orientations agreed with the pairing at three non-package primes, including nonzero values on four such changed representatives. No production collection was opened.

## 1. Exchange at fixed slots

**Proved.** Let \(H=\sum_{l=0}^{7}h_l\), \(z=h_8\), and \(h_9=-H-z\). On covectors \(g\) fixes the horizontal subspace and sends \(z\) to \(-H-z\). It has \(g^2=1\) and determinant \(-1\). Its inverse transpose on vectors sends \(e_i\) to \(e_i-H_i\partial_z\). The neutral forms and the charged horizontal potential are fixed. Thus relabeling a placement by \(\tau=(8\;9)\) takes the orientation-1 vector at label 8 to the orientation-2 vector at label 9 in the same *physical slot*, for the same row and axis. The coloring and Wick sign at this stage are identical. I checked the input transformation on the ten momenta and all 1,048 released row/axis polarization packets.

**Proved.** At fixed scalar integration variables every internal covector is linear in the external momenta. BF tensors are built from evaluations, antisymmetrization and identity maps. Each J tensor contributes one contravariant volume symbol. All basis changes cancel along contracted internal indices, leaving one factor \(\det g\) per J. The unique external-vector site and the BF count give exactly five Js including hubs. The numerator therefore changes sign. The integer placement determinant has two five-column blocks, so it acquires \((\det g)^2=1\). The chart sign \(\chi=(-1)^{m_1}\), with \(m_a=L_a-1\) and zero-based paths, stays fixed. This proves the raw weight identity \(W_2(\tau p,t)=-W_1(p,t)\).

## 2. Rational integration and change of presentation

**Proved.** On each path write \(Q_{ae}\) for its prefixes including zero, \(P_a\) for its total, and \(b_a=\sum_e\lambda_{ae}Q_{ae}\) for their simplex average. The directed current is \(q_{ae}=Q_{ae}-b_a+x_a\sum_b b_b\). This is the frozen functional: the prefix generating series is \(\prod_e(1-Q_{ae}\cdot t)^{-1}\) and its degree-\(\kappa\) coefficient is multiplied by \(\kappa!/(m_a+|\kappa|)!\). Multinomial transport expands the offsets, with the angular weight \(x^{5-m}/4\) against the symmetric Dirichlet law. These are identities over \(\mathbb Q\), including the constant measure for a path with no interior. The degree is at most eight, within the tables. The source implementations are `i8theta.py:178–214` and `theta_kernel.c:179–208`.

**Proved.** Simultaneous reversal \(R\) interchanges the hubs, reverses each interior list, and interchanges Sp and Sm. Reverse the segment fractions too. The new prefix is \(P_a-Q_{ae}\), the new average is \(P_a-b_a\), and \(\sum_aP_a=0\). The new directed current at the corresponding edge is \(-q_{ae}\), so its momentum *incoming at the vertex* agrees with the original. An equal-length path transposition \(S\) permutes complete paths, both sets of simplex coordinates and the gamma path at each BF hub. These changes preserve the scalar integration measure and the exponents \(5-m_a\). They also preserve the chart sign, independently of the orientation of the permutation of the path variables.

**Proved.** Let \(e\) be the sign of the induced permutation of the 13 edges and \(b\) the product of signs for the six BF pairs whose two internal vector slots must be restored to increasing edge order (one minus per reversed pair). Permuting every entry in the Wick word contributes \(e\), sorting within pairs contributes \(b\), and permuting two-entry blocks contributes \(+1\). The external-vector site's singleton stays last. Hence \(\sigma'=eb\,\sigma\).

**Proved.** The integrated numerator changes by that same local factor \(b\). Each two-internal-vector BF is alternating in its ordered vector arguments. At Sp/Sm, reversing incident edges transposes the two exposed indices and exchanges the vertex types. The momentum on the covector edge is incoming as before, and the external vector retains its own argument. At J, the three complete covector legs are symmetric: in \(\det(\alpha_1,p_2,\alpha_2,p_3,\alpha_3)\), interchanging the last two momentum/potential pairs has positive sign. To interchange the first two legs, substitute \(p_1=-p_2-p_3\). The repeated \(p_3\) term vanishes, and swapping the two potential columns cancels the remaining minus. This treats both interior and hub J tensors. Transposing successive chain indices along a reversal only changes their contraction order. These are the arrays and endpoint rules in `theta_kernel.c:77–170` and `i8theta.py:67–106`.

**Proved.** The placement Jacobian has the remaining factor \(e\). Under \(R\) it changes by \((-1)^{\sum_a\binom{m_a}{2}}\) from reversing its interior rows. The edge permutation has exponent \(\sum_a\binom{m_a+1}{2}\), differing by the even integer 10. Under \(S\), let the equal paths have \(m\) interiors. Switching row blocks gives \((-1)^{m^2}\). Switching their routing vectors and fixing the third is a determinant-minus-one map of the routing plane: the three routing vectors sum to zero and any two form a basis. It acts on five coordinate copies, giving \((-1)^5\). The result equals the edge sign \((-1)^{(m+1)^2}\). Consequently the product of Wick, chart, Jacobian and integral is invariant under each generator and their composition.

## 3. Orbits, support and direct checks

**Proved.** Sorting an assignment within each path preserves the Jacobian zero test. Charged relabeling preserves the determinant, and the generator laws preserve its absolute value. The chunked enumeration covers all remaining ordered placements and selects the least flattened member of each orbit. Relabeling commutes with the slot action. Reversal moves a path containing at least two distinct labels, and an equal-path swap, with or without reversal, interchanges disjoint nonempty label sets. Therefore the action is free. There is a unique presentation map \(u\) from \(\tau p\) to its canonical representative. Transport the coloring, including its vector position, by \(u\). Applying the construction again returns to the original colored graph. Thus the map is a bijection preserving unit orbit multiplicities and negating each paired weight.

| [checked] Shape | Canonical placements | Charged exchanges requiring recanonicalization | Fixed exchanged placement orbits |
|---|---:|---:|---:|
| 166 | 115,200 | 0 | 0 |
| 256 | 230,400 | 0 | 0 |
| 346 | 230,400 | 0 | 0 |
| 355 | 184,320 | 6,912 | 0 |
| 445 | 207,360 | 0 | 0 |

**Checked.** My census applied its own reversal, swap, colored-slot map and Wick-word sorter. It examined the complete nonzero assignment support and all 640 coloring/action combinations including identities and compositions. The only change needed to recanonicalize a charged exchange was the equal-path transposition on shape 355. The additional generator tests covered reversals as well, including compositions. At prime 40000003 the supplementary direct checks compared 1,056 integrated pattern coordinates, 997 nonzero, across both orientations and every available nonidentity presentation map on a sampled placement of each shape.

**Checked.** The sample was fixed by seed 202611270645 before evaluating integrals. It contains four reservoir-sampled placements per nonempty shape/action class, 24 placements total, with three sampled rows and all four axes per placement. Each frozen-kernel call evaluated every selected coloring and used the full path and angular moment tables. I compared the raw partner at \(\tau p\), then the signed partner color by color at \(\operatorname{can}(\tau p)\), and finally their coloring sums. At **each** test prime (40000003, 49000027, 60000011) all 1,152 paired coloring coordinates and all 288 orbit-sum coordinates passed. Of the 288, 269 were nonzero, including 40 from the four changed-representative placements.

**Checked.** For example, the sampled shape-355 placement \(((1,7),(8,5,4,2),(9,3,6,0))\) pairs canonically with \(((1,7),(8,3,6,0),(9,5,4,2))\). At prime 40000003, row 3, first horizontal axis, the two signed coloring sums are 1842083 and 38157920. Their sum is precisely the prime. The rational conclusion follows from the weight-preserving presentation maps and the raw exchange sign. The modular evaluations test their implementation.

**Checked.** The source seal `d0f4a71bde8b622a0416268faac71e4c1b3d9652006300c7fbcc736d533397fb` and proof draft digest `f5829f7965a9c84eef6aedc5b534ac688c16333f185f4829adba9c26e2aa8c01` were verified. I compiled private copies of v1.1 under the audit folder, with the Python, C and fixture hashes pinned to the source report. Computations ran serially on one core at niceness 19. To repeat the checks with the isolated inputs, run audit_exchange_orbits.py with I8_PRIME=40000003, then audit_exchange_integrals.py once per listed test prime, and audit_exchange_generators.py at 40000003. The following files record the code and results.

| [checked] Audit file | SHA-256 |
|---|---|
| `audit_exchange_orbits.py` | `8179311eb4e346229adc45d69a275e873ffd4df4a9e8f8700b55a2e1bd001284` |
| `audit_exchange_integrals.py` | `18733a73b46b64305b968d30c0768fbdcac14430ae205845fa9ceaef4964618c` |
| `audit_exchange_generators.py` | `451366798f35038292d2f03744c7b85fc3d1a689554e86ab9f9e341a093ffc6f` |
| `exchange-work/orbit-census.json` | `43fb3b6ccb70779e919560d773618f80a3bdf502f3fe9280b44273422d7add83` |
| `exchange-work/generator-checks.json` | `ec2900b4218e78a5b721edb313aa50ae79e9eec86c62884a9faf5401477130e2` |
| `exchange-work/sample-40000003.json` | `a204ee4a4c6edc9aae5adea42bab644a19022552f66988de71e3908903c06d9b` |
| `exchange-work/sample-49000027.json` | `be7eb07b049194b0c42ffae6bd7ad303de34f109a97636453c5b6f62da82188f` |
| `exchange-work/sample-60000011.json` | `b9cb48d027499014052b13dd146cea0b967185021d69ba88b110409b078dff84` |
