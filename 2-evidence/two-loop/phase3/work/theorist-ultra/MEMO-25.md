# Memo 25. The complete bosonic action corner on one A12 partition

20 November 2026. I obtain two nonzero exact contributions on the partition of Memos 21 and 23. With the rigid ghost on the all-form path and a first spin FP ghost at the transformation vertex, the complete bosonic action corner gives \(-191158237519/14221644595200\). With the rigid ghost at the transformation itself, its \(H\psi\) second variation gives \(-257868796873/37247164416000\) at the same bosonic action corner. Both order sums and the graviton fluctuations in both right slots are included. These are two specified stripped contractions. Their relative factor in the parent BV/Wick sum has not been assigned here. The ordinary action also has fermionic cubics.

## Slots and measurements

Keep A12 fixture 0, axis 0, orientation 0, with line A carrying four neutral forms and the charged upper form \(02845\); line B carries four neutral forms and the charged gravitino \(16937\). These strings specify the matter sets, and every row below sums all \(120^2\) matter-order pairs. At the transformation junction B supplies a gravitino. Its right end is a boson, as is the right end of A. \(C,H\) in the table label three-form and metric fluctuations at those two right ends in order. The \(CC\) entry combines both the ordinary stress and CS cubics with their coupled sign, as derived in Memo 24. \(HC,CH\) come only from the form kinetic term. \(HH\) is the Einstein–Hilbert cubic. Every row is in the Fourier, spinor and canonical units specified in Memos 13 and 23.

| Right end of A, B | Rigid ghost on A | Rigid ghost at transformation |
|---|---:|---:|
| \(C,C\) | \(-165693516539/28443289190400\) | \(-2818422967/877879296000\) |
| \(H,C\) | \(-111959938901/23702740992000\) | \(-10857572647/4740548198400\) |
| \(C,H\) | \(-98843577731/47405481984000\) | \(-4552904351/43455025152000\) |
| \(H,H\) | \(-1594783693/1975228416000\) | \(-38169559469/28970016768000\) |

With the rigid ghost at the centre, A is the ordinary all-form Hessian line. Only its left metric can enter. For \(\psi=v\otimes t\), set \(L=G_1(\Omega,t),\ D=G_2(\Omega,t)\). Differentiating the curved gamma one-form and two-form in the symmetric coordinate metric gives
\[
 8R^H_{,H\psi}=v\otimes (HL)+(HL)\otimes v,\qquad
 8R^C_{,H\psi}=-(H\cdot D)\wedge v .
\]
Here \(\psi\) has a coordinate covector slot, identified using the fixed flat metric for component storage. The metric dependence is in the gamma coframes. Neither \(R^H\) nor \(R^C\) has a potential derivative with respect to \(C\). These facts exhaust the transformation tensors with one external rigid ghost and these fixed bosonic action slots. With the rigid ghost on A, the source is the first variation with \(\eta,\psi\) of Memo 23; its FP sign convention there strips the bare spin inverse's common minus. The six-denominator contacts on A are included in the path column.

## A nonconserved metric at the right boundary

A right metric source from an action cubic does not generally obey the free de Donder constraint off shell. If the bare rigid mark is the very first step on that input, its \(\slashed p\gamma(\delta_H)\Omega\) term has no preceding flux to which the inverse-shell Ward identity could apply. It nevertheless gives zero in the seven-denominator read for this geometry, including arbitrary polynomial derivative markings on the right. This is a property of the full five-spin-vertex prefix.

Any order except two neutrals on either side of the upper flux vanishes off shell by the neutral triple identity of Memo 18. In the remaining orders each neutral pair is a scalar times \(\gamma(\Phi_1)\gamma(\Phi_2)\gamma(f_4)\), where the two transverse factors map only \(\Lambda^3 D\) to \(\Lambda^1 D\), \(D=\langle e_0,\ldots,e_3\rangle\). The right pair therefore outputs degree one with no \(e_4\). To enter the left pair the two slashes surrounding the all-upper degree-four flux must give a net degree change of minus one: its input to \(\gamma(f_4)\) must have degree four and contain \(e_4\). Exactly one slash must use the normal \(q\), the other a lowering tangent component \(x_{f_i}\). Thus the sandwiched map between these projected sectors is divisible by \(q\) and by the ideal of dual tangent variables. It has zero pure cubic normal term. In the mixed Wick derivative the remaining \(e_i\) differentiation sees the right end at pure-upper momenta. There \(\slashed p\gamma(\delta_H)\Omega=2(p\cdot\delta_H)\Omega\), killed already by one neutral. This identity holds for every pure-upper displacement, so its upper derivative still vanishes. For a terminal form defect the corresponding \(\slashed p\gamma(\iota_p C)\Omega\) is zero there by \(\iota_p^2=0\). The terms with an explicit \(p^2\) are six-denominator pinches already killed by the upper sandwich or neutral triple. This argument explains why the actual right metric can be used without imposing an artificial off-shell conservation constraint. The independent original-numerator replay last_spin_block.py tests 336 individual jets, including separate Wick components, on a general simultaneous metric and form source.

For any nonterminal bare mark with a metric source at the right, the first ordinary outgoing form is exactly transverse. If the immediately preceding step acts on the initial metric itself, it has no outgoing stress contribution. This suffices for the two-pinches proof. A right form from an action cubic always enters through its derivative in the kinetic term, and through a derivative after integration by parts in the CS term used here. Thus its source is exactly transverse. A reduced form moment table extended to arbitrary single basis columns is used below only after assembling these transverse right sources.

## Momentum moments and four action vertices

The momentum at the source leg of the action is \(p_c=-p_A-p_B\), where \(p_A,p_B\) are the two right test momenta. Every bosonic action cubic has two derivatives. Consequently the two open-line tables with right marks of orders zero, one and two suffice for the entire corner, including derivatives on the canonical source leg. At each line form the normal coefficient *after* multiplying by the marks. A single normal mark reads the zeroth coefficient. Two normal marks on the same line vanish. Marks on different lines keep their independence.

For an open table on post-propagator metric sources let the coefficients be \(b_{ij}\) on one symmetric coordinate for \(i\le j\). Before coupling the reversed right metric to an action define
\[
 H^\leftarrow_{ij}=\frac{2 b_{ij}}{2-\delta_{ij}}
       -\frac29 g_{ij}\sum_{a\le b}g^{ab} b_{ab}.
\]
Raise both indices for the usual Witt storage. This is the transpose of the full de Donder numerator; off-diagonal metric coefficients occur only once in the open table. At a reversed three-form use the metric-dual exterior basis including its permutation sign. For example when A is a metric and B a form the effective right source on A is \(P J[p_c\wedge R^C,g_B]\). One term needs the ordinary marked B table and a first momentum mark on A; the other needs the twice-marked B table. An independent computation contracts this affine metric source with the two operators of Memo 24 at each simplex point. It agrees on the whole \(HC\) path entry.

For the three-graviton action I used the project's independent gravity_cubic_cost.py Christoffel polynomial. It expands the volume and all three inverse metrics in the integrated \(\Gamma\Gamma\) Lagrangian, and eliminates \(p_c\) by momentum conservation. Polarizing each twice-occurring rank-one vector into a symmetric metric and enumerating the metric pairings gives 57,845 nonzero component monomials with the allowed momentum directions. The separate Ricci-density replay evaluates \(-\delta^2(\sqrt g\,G^{ij})H_{ij}\) using the actual varied inverse metric and Christoffels. All six generic off-shell tests give the identical signed cubic; no transverse gauge reduction or on-shell substitution is used in its construction.

The four-table moment calculation uses arbitrary-precision integers batched over the 84 degree-seven simplex points. The full twice-marked companion contains 29,529 nonzero entries. Running its first-mark extraction alongside it reproduces all 4,875 earlier coordinates exactly. The mixed right-metric table has 8,423 entries, with 63 nonzero among 81 independently integrated selected moment entries. On A the reduced rigid table has 11,438 entries; the ordinary left-metric table has 38,218. The coupled form and de Donder defects of the rigid table vanish even with one extra spectator momentum mark; the mixed ordinary right-metric table obeys the same tests. These checks concern the cut coefficients after integration, not a claimed off-shell constraint on the original action source.

## Scope and replay

The comparison fixes one of the 231 hard fixtures, one partition, one trace axis and one orientation. It does not include the reverse spin-to-diffeomorphism/form mark, the fermionic action cubics, other charged allocations, the lower classical and quantum matching, the graph symmetry factors, or boundary projection. Neither column on its own detects the value of \([A_2]\).

Run hard_bos_junction_placement.py for the central column and add --path for the marked column. hard_junctions.py performs the marked contraction independently. hard_port_check.py --both checks Ricci and the right constraints. The four moment/table builders use --full --save to regenerate their JSON; the existing single-marked input and released external waves are pinned upstream. gravity_cubic_cost.py has SHA-256 4436439534f3734efc16b824b182c76046d7162a90fcfed0a3c9fe74aad79fb3. The local replay and table digests follow.

- last_spin_block.py — efec94939f904cc96a130dcd1b14958a28aa9ff9c7f9fafa4d521cdb7f9383f1
- hard_batched_mixed.py — 53abe7712dc9abee434dc762c297c3c812c8a162a9361fa3848a0e087761d41e
- hard_rigid_moments.py — 9a872057736f997ba0ead540b6991bd70b30d4937aa1dc9f524ee062951bb616
- hard_mixed_metric_moments.py — 3b128162afb2066dd2bd87d285ade48c01637e56a3fba98eec3aab1606218c58
- hard_ordinary_bos_moments.py — 2d93574eedca25575f1ce9647a2233b6a2f3c16af215584ed291b2504ece62ba
- hard_metric_port.py — 214101aa88fb7dafbba378824af15ab55eeb42602e2e32a70263e0c8b7074303
- hard_junctions.py — 7c77f93ec30ee25ad5667830e94cb5f2dbf327021081b7a0ddce59522ad28e1f
- hard_port_check.py — 9d783755ea77d1bc4151763db893722d1507b7848202dd0707742dc8332b7b23
- hard_bos_junction_placement.py — fa7acc4c74a9e19ea348bafccad61a1ad861d4fdccad5690915132b213ca9ce3
- hard-first-rigid-moments.json — 159a49d9b3dc6ad206e7e73c3a3f5053b54b45c14d4dab9be79c574e633ca273
- hard-first-ordinary-bos-metric.json — e89d93718e543be8b565d45350f3b35012b311857408fdfb5bacdfdf8dea7f23
- hard-first-twice-marked.json — 201064ae93da78242560bd54209bf0526e6e982b0977f6c56d785b2a269ed588
- hard-first-mixed-metric.json — 8f01f38a85ef1d8c1bf958d27df0578f889f354afa09cb14c8d674b662227412
