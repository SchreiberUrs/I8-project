# An explicit finite Fourier detector and its minimum momentum rank

20 November 2026. The 271 Taylor jets of Memo 27 can be replaced by **214 finite Fourier ensembles**. Each has three scalar frequencies for \(f\) and three for \(g\), with \(V=df\wedge dg\). Each ensemble has a single total neutral momentum, a known rational combinatorial weight for every constituent polarization, and a vanishing pure-neutral gravitino return at every intermediate momentum. The resulting rational detector gives \(P=1\) and annihilates all 430 reduced upper columns. Its existence does not require evaluating any limiting family of increasingly many Fourier modes.

## The finite rule

The detector file contains the six four-vectors for every ensemble, the three \(k_i\)'s followed by the three \(p_r\)'s. There are 80 distinct frames. Their first two respective directions are \(e_0,e_1\) and \(e_2,e_3\), and the two extra vectors are small integers. The nine candidate neutral waves have \(h_{ir}=k_i+p_r,\ a_{ir}=p_r\). For an ensemble with margins \(m,n\), take the sum over all \(3\times3\) nonnegative integer tables \(t\) with these row and column sums. A table means eight neutral waves with multiplicities \(t_{ir}\), weighted by \(1/\prod_{ir}t_{ir}!\). Multiply this sum by its signed rational detector weight. The file clebsch-fourier-214-detector.json supplies the ensemble labels, margins, exact numerators and common denominator. These weights already give one on \(P\).

Every such table in one ensemble has total \(H=\sum_i m_i k_i+\sum_r n_r p_r\), which is nonzero on all selected frames. An \(SL(4,\mathbb Q)\) change sends each \(H\) to \((4,2,2,3)\) as in Memo 27. For example, when \(H\) and the target are independent, choose a functional \(\lambda\) taking one on both and use \(I+(H_{\rm target}-H)\lambda\). Collinear nonzero vectors can instead be completed to equal-determinant rational bases. The file includes the 214 exact determinant-one centre maps and the occupation tables, so these steps can be applied directly with rational arithmetic. Thus the original charged centre can be used.

| \(f\) margins | \(g\) margins | Ensembles | Polarization products per ensemble |
|---|---|---:|---:|
| (6,1,1) | (4,3,1) | 34 | 8 |
| (6,1,1) | (5,2,1) | 5 | 8 |
| (6,1,1) | (4,2,2) | 21 | 9 |
| (5,2,1) | (5,2,1) | 48 | 12 |
| (5,2,1) | (4,3,1) | 78 | 13 |
| (5,2,1) | (4,2,2) | 28 | 16 |

There are 2,539 product occurrences, all with nonzero individual neutral waves. Their numbers of distinct neutral wave types are respectively \(3,4,5,6\) in 48, 693, 1,454 and 344 products. Counting distinct orderings of the neutral labels within each product gives **8,073,632** in total, or 86.7% of \(231\cdot8!\) for the generic original products. This is a combinatorial comparison; the full costs of charged propagation, loop tensors and lower restoration require separate estimates.

## Exact certificate

For each rectangle \(i,j;r,s\), the paired determinants for the two diagonals are opposite. The merged terms cancel on the same six spectators. The remaining binary contribution is therefore the signed mixed difference of the four endpoint values at \(k_i+p_r,k_i+p_s,k_j+p_r,k_j+p_s\). All 787 local graph responses are computed this way. A separate source program enumerates three ordered modes in the cubic graph and five in each quintic graph, partitions their scalar amplitude margins, and sews over the distinguished bivectors. It agrees with the local particular on all 214 rows. Every one of those source values is nonzero.

Let \(A\) be the new integer binary matrix, \(L\) the 42 old primitive separating rows, \(G_0\) the original raw binary, \(S\) the eleven local scalar lifts and \(U\) the actual eleven upper columns after the \(L\) projection. The certificate gives \(\alpha\) on the 214 ensembles and an auxiliary \(\eta\) on the 42 old rows, satisfying
\[
 \alpha^t A K=\eta^t L G_0 K,\qquad
 \alpha^t A S+\eta^t(U-LG_0S)=0,\qquad
 \alpha^t P=1 .
\]
The first identity transfers the 419 relative annihilations because each such local upper lies in the homogeneous space. The true unrestricted upper differs from \(S\) by a homogeneous column, giving the second identity its physical column interpretation. All equalities are rational and checked after clearing denominators. The construction used one 256-square exact solve. The common denominator has 1,807 digits. Unlike the interpolant in Memo 27 this shorter rule was solved directly for annihilation and normalization. Both results are reduced and strict. The charged lower Ward variations and the matched quantum class have not been computed.

## Why momentum rank four among the neutrals is necessary

Suppose every neutral momentum of a product lies in a subspace \(U_3\subset D\) of dimension at most three. Every daughter root momentum \(w\in\{h_i,h_j,h_i+h_j\}\) is also in \(U_3\). In a local determinant \(t_{s;ab}=\omega(h_s,a_s,h_a,h_b)\) only the class of \(a_s\) modulo \(U_3\) is visible. For a chosen vector outside \(U_3\), each determinant is therefore that spectator's scalar coefficient times a three-dimensional determinant of momenta. The product of six such determinants is a marked common-factor evaluation. This works separately for every daughter; the outer \(d_{ij}\) may be arbitrary.

Here is an independent proof that the archived common-factor tests exhaust these evaluations. The six interchangeable three-dimensional momenta have degrees at least two. The distinguished root has degree \(r\) from two through six. Total degree is eighteen. By the \(GL_3\) alternant formula, the multiplicities of \(\det^6\) in those five marked spaces are \(22,11,6,1,1\), totalling 41. rank_three_ceiling.py computes this by enumerating the multisets of six scalar monomials and multiplying their weight multiplicities by the Weyl alternant. The released 140-by-787 common-factor table has rank 41 modulo both 1009 and 1013. Thus it attains the rational ceiling. On that entire table all 364 columns \(K\) and the difference \(c_*-S\beta\) vanish identically, where \(\beta\) is D2's eleven-vector of physical scalar weights. It follows that every such binary row satisfies
\[
 A K=0,\qquad A c_*=A S\beta .
\]
In particular, arbitrary combinations of these rank-at-most-three neutral rows that kill the eleven true uppers also kill the source. This holds for general polarizations and for correlations across different three-planes.

Consequently every normalized strict rule of this type must use some product with four independent neutral momenta. The charged \(e_4\) then supplies a fifth independent null direction. A nondegenerate nine-dimensional plane has Witt index at most four, so it cannot directly contain that whole strict momentum configuration. This explains why the strict detector and its exact Killing neutrals still need a comparison or a limiting construction for the nondegenerate plane measurement. Memo 28 gives the corresponding first-order obstruction for the lower-null regular shear.

## Replay and provenance

clebsch_fourier_exact.py --verify checks the rational witness from the integer tables without FLINT. Adding --replay-jets rebuilds all Fourier rows and cubic/quintic sources. clebsch_fourier_margin.py constructs the endpoint polynomial and occupancy tables. clebsch_margin_screen.py and clebsch_fourier_select.py record the selection procedure. rank_three_ceiling.py verifies the dimension count and all common-factor identities. All public separation inputs use the hash pins of hard_centre.py and neutral_sewn_factor.py.

- clebsch-fourier-214-detector.json, SHA-256 e8dc4f3b1231ae5d0acf7892879558f95a788f25bdaff698d944be4cbbed3942.
- clebsch-fourier-214-integers.npz, SHA-256 c305feeca74a1df2a6b1bf36e48db75230636bd03d2b0e388f0e68957ba6491a.

