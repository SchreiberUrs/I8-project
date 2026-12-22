# Pricing the individual normal-occupation patterns

21 November 2026, 01:13 UTC. The best complete forecast is now **\(3.29815\times10^{15}\) worker-seconds**, including \(3.19444\times10^{15}\) lower graph seconds. The saving from Memo 65 is \(2.58311\times10^{14}\) seconds. The capacity remains 2,746,742 lower and 65,276 upper products. The new classical dictionary combines bosonic and fermionic readings with different normal charges. It permits the allocation to move 238,762 readings from rank four, weight four into the cheaper rank-three weight-two stage.

## Which physical pairs can be chosen separately

On the simplex let the two hard spinor rows, rescaling their hard columns by nonzero constants, be \((1,0\,;\,1,1,1,1,1,1,1)\) and \((0,1\,;\,1,1,1,1,1,1,-6)\). Vectors of \(W\) have support on the first six residual slots and sum to zero there. Projecting \(l_1\wedge l_2\wedge\alpha\) onto either complementary hard-bit orientation gives a residual \(z\wedge\alpha\). Up to a nonzero scalar the two \(z\)'s differ only by a factor \(-6\) at the seventh coordinate. Every coordinate monomial of the two reduced tensors is therefore proportional, by a known nonzero scalar independent of \(\alpha\). The eight-flavour product has the same property. It permits a different complementary hard pair for each residual occupation histogram in a single rank witness. The projected hard state for one actual measurement is definite. No such proportionality is assumed at a generic quantum site. [Direct integer checks of 924 one-flavour coordinate pairs](ward-adaptive-anchor-pivots.json), [replay](ward_adaptive_anchor_pivots.py).

Six pure complementary pair choices were priced: two opposite extremal normal metrics, two opposite tangent metric dyads of normal charge zero, two opposite forms at doubled normal charges \(\pm2\) or at zero, and two opposite gravitini at doubled normal charges \(\pm3\) or \(\pm1\). The transverse \(\mathrm{Spin}(7)\) weights of the neutral metric and form representatives are respectively \((2,0,0)\) and \((1,1,1)\). At their normal grades these occur only in the stated species. The charged form has transverse weight \((1,1,0)\). Every odd Fock state is a gravitino.

For the seven residual normal occupations use the sorted histogram \(h=(d_1,\ldots,d_7)\), \(0\le d_i\le8\), \(\sum_i d_i=28+2w\). Odd occupations are pure gravitini. Occupations zero and eight are pure extremal metrics. For each of the other three even occupations allow every physical metric and form. At each histogram and anchor the number of distinct soft species profiles is precisely \(\prod_{d=2,4,6}(1+\#\{i:d_i=d\})\); the program verifies this for every entry. It prices 13,581 different nine-leg profiles after de-duplication across anchor families, including 7,410 new queries per bare and compiled graph counter, and compares the two dressed rates on each profile. The tariff for a histogram is the least maximum over its six eligible hard-pair choices. [Adaptive profile pricing](simplex_adaptive_anchor_price.py), [full histogram tariffs](simplex-adaptive-anchor-price-0246.json).

## Proving coverage for a price cutoff

Use Memo 65's \(GL(8)\) decomposition at the witness. The choice of all occupation patterns in an \(S_7\) orbit of \(h\) commutes with flavour changes of basis. The two hard-bit formulas transfer the raw span to any of the separately selected complementary pairs. For each source multiplicity \(\mathbb S_\nu W\), wedge with the eight compulsory \(z\)'s puts the highest flavour line in the external \(GL(7)\) Schur type \(\tilde\nu=(8,\nu_1,\ldots,\nu_5)\). The total dimension available on this line from histogram \(h\) is at most
\[
 \frac{7!}{\prod_d m_d!}\,K_{\tilde\nu,h},\qquad m_d=\#\{i:d_i=d\}.
\]
The Kostka number counts semistandard tableaux, or repeated horizontal-strip removals of the histogram sizes. If the sum of these numbers for an entire proposed menu is smaller than \(\dim\mathbb S_\nu W\) for some \(\nu\), that menu cannot separate the full rank-three linear Ward tensor on this model. This gives a lower threshold **for this fixed single-witness histogram test with the specified tariff**. It places no lower bound on every possible detector, on covariant global contacts, or on the quantum evaluation itself. [Dimension replay](ward_histogram_capacity.py).

Sort whole histograms by their rate and include them up to this dimension threshold. At each prescribed histogram sample binary \(8\times7\) occupation tables with the required column heights \((1+h_i(\nu))\) on the flavour factors and the specified external degrees. The program starts from the bipartite greedy realization, makes degree-preserving two-by-two switches and permutes the sites. It checks every sampled degree vector exactly. The reached minor certifies rank regardless of sampling uniformity. The permutation matrix-unit calculation and the characteristic-zero lift are those of Memo 65. At **all five tested cutoffs**, the inexpensive allowed span reached the full dimension for every partition, so the dimension threshold was attained.

| Pricing rank | Weight | Allowed histograms | Partitions with certified full rank | Maximum worker-seconds per product |
|---:|---:|---:|---:|---:|
| 3 | 2 | 99 | 63 | 681,505,992 |
| 3 | 4 | 54 | 40 | 538,301,402 |
| 6 | 2 | 30 | 63 | 3,969,455,821 |
| 6 | 4 | 39 | 40 | 3,967,365,776 |
| 6 | 6 | 33 | 18 | 3,726,488,417 |

[Sampled-coefficient and rank replay](ward_histogram_orbits.py), [rank-three weight two](ward-histogram-adaptive-w2-r3-n99-p65521.json), [rank-three weight four](ward-histogram-adaptive-w4-r3-n54-p65521.json), [rank-six weight two](ward-histogram-adaptive-w2-r6-n30-p65521.json), [rank-six weight four](ward-histogram-adaptive-w4-r6-n39-p65521.json), [rank-six weight six](ward-histogram-adaptive-w6-r6-n33-p65521.json).

## Allocation and scope

The cost replay reconstructs the complete original A22 direct schedule, including zero-drop stages, and reproduces exactly its \(3.648823549832280\times10^{15}\) lower graph seconds before adding offers. It reprices each certified histogram set at every rank and orders the resulting stages by cumulative whole-product price. The ordinary rank-three weight-two stage now covers 1,125,200 products at \(6.81506\times10^8\) seconds each. The rank-five weight-two stage caps at \(2.35908\times10^9\), and the rank-six weight-two stage at \(3.96946\times10^9\). The rank-three weight-six family also subsumes the earlier separate double-angle stage in the sorted schedule. These tariffs include the archived lower-arity choices.

The resulting lower graph total is **\(3.1944375188216515\times10^{15}\)**, and the complete graph-plus-period forecast is **\(3.298145649647851\times10^{15}\)**. The one-loop and two-loop matching conditions are unchanged, and none of the prices supply a value for the matched breaking. [Reordering and baseline check](simplex_reordered_allocation.py), [new schedule](simplex-histogram-allocation.json), [portfolio replay](simplex_histogram_allocation.py).

