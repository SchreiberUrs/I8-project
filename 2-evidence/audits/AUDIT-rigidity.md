> **Editorial note (release, 17 November 2026).** This independent audit report is preserved as written by the auditor agent. It audits claim O2-rigidity; the historical typo it records (2N−6−p for 2N−6−2p) occurs only in provenance/collab/order2/RIGIDITY-order2.md, not in the paper. For the current status of every claim see `../CLAIMS.yaml`.

**Verdict: verified with a correction to the historical note; no error affecting O2-rigidity was found.** The independent exact character counts and decisive minors agree with the published article. The resumed audit completed the seven- through nine-factor differential replays, the generic-Ward-to-Euler-quotient argument, the ordinary BV valence induction, and every command in `rigidity-exact.zip/REPLAY.md`; it also reran the separate full 129-minor entry reconstruction. R1 is **verified with corrections** and R2–R6 are **verified**, with the physical, geometric and classical inputs listed at the end. The recorded correction is `q₀=2N−6−2p`, replacing `2N−6−p` in the historical `RIGIDITY-order2.md`; the published article already has the correct formula. It changes neither the inventory nor the result. The conclusion is vanishing of the stated weight-three degree-eleven groups, and ordinary local action equivalence in the fixed asymptotic and lower-field sector—not a new existence or unrestricted superspace-equivalence theorem.

Audit date: 17 November 2026. No helper agents were used. Public `I8/` was read-only. All computations used integers, rational numbers, or the exact prime field of order 8388593. Scratch files were removed after recording this report.

## R1. Inventory — verified with corrections

The physical coefficient weight of a term with translation degree `p` and spinor degree `q` is `3 + p + q/2`. At the minimum coefficient weight `N`, therefore,

\[
q_0=2N-6-2p,\qquad m=(11-p)-q_0=17-2N+p.
\]

The original proof's `q_0=2N-6-p` would instead give `m=17-2N`, contradicting its next formula. For example, `N=6,p=2` requires `q_0=2`: the coefficient weight is then `3+2+2/2=6`. The stated erroneous expression gives `q_0=4`, whose coefficient weight is seven. The correct position is `m=9-2=7`.

The article has already corrected this sentence. No change to the table or to the implemented position formula is indicated by my computations. The requested correction is to reconcile the original proof text with the article, not to alter the verified counts.

I wrote a new Python program without importing any submitted character or determinant routines. It builds symmetric and exterior characters by Newton identities, with exact divisibility checks at each degree; enumerates fermionic occupations and external SL2 types; and extracts the SL2 × G2 multiplicities using the Weyl denominator. It compared every nonempty branch's `(k,T,h,i)`, multiplicity, and three neighboring dimensions with the submitted inventory. The results are:

| N | p=0: branches / middle dimension | p=1 | p=2 | Largest neighboring dimension |
|---:|---:|---:|---:|---:|
| 6 | 1 / 60 | 4 / 855 | 7 / 1292 | 760 |
| 7 | 2 / 172 | 6 / 1207 | 9 / 1184 | 1379 |
| 8 | 1 / 51 | 5 / 270 | 5 / 280 | 780 |
| 9 | 0 / 0 | 1 / 5 | 2 / 23 | 111 |
| 10–14, each separately | 0 / 0 | 0 / 0 | 0 / 0 | 0 |

## R2. Six factors — verified

Using independently constructed weights of `L`, `Λ²L`, and `L⊗Λ²L − Λ³L`, I obtained 55 weights with multiplicity. Newton identities for `Sym⁶`, followed by the alternating GL5 Weyl coefficient at `(3,3,3-u,3-u,3-u)`, gave **4, 8, 0, 0** for `u=0,1,2,3`. For larger `u`, the negative last weight excludes a polynomial constituent.

My own rational Gaussian elimination on the submitted 12×48 tableau matrix gave:

| Normal order | Rows, zero-based | Columns, zero-based | Determinant over Q |
|---:|---|---|---|
| 0 | 0–3 | 0,1,3,4 | `535412629290643/323182329120` |
| 1 | 4–11 | 31,32,33,34,35,36,37,39 | `-764232010145296000/43133267146675691` |

The full minor on columns `0,1,…,10,13` also reproduced

`-16505803525652796382891979233/455676185900206297881398344244432530500000`.

I inspected the batch-2 `layout_at` and `run` construction, the relative-duality explanation, and the G3/G4 physical comparison. The degree-zero budget at six factors permits only six soft slots, no hard factors and no radical slots. Its determinant twist is `det³`, and the normal coordinate piece is the Cartan product `S_(u,u,u)L`, not the unrestricted symmetric power of ten normal coordinates. The selected source columns have one radical slot and six soft factors. Their diagonal boundary is the radical action by Leibniz; a two-radical bracket cannot contribute. Normal-changing terms do not affect these diagonal minors. Surjectivity on both nonempty degree-zero normal pieces, together with finite normal support in this isotype, proves the needed degree-zero vanishing under that comparison. This avoids inferring it merely from injectivity of the following localization arrow.

This audit independently recomputed the characters and determinants, but did not regenerate the complete rational tableau matrix from physical tensors. The earlier physical identification, the other six-factor translation rows, and the rank-two edge identification remain explicit imported inputs.

## R3. Seven through nine factors — verified

My independently written elimination code reproduced every requested minor. On resumption I also used a new, independent fraction-free Bareiss implementation, checking exact divisibility at every step. For the 129-minor this computes the determinant of the actual integer coefficient matrix, not just its finite-field reduction: it is nonzero, has 330 decimal digits in absolute value, and reduces to 1914888. The SHA-256 of its signed decimal representation is `f8f02d648a2a7bb8f174472e30082994c8320b455e11d3c5d748b6c05bb94761`. For the 45-minor, Bareiss on the integer representatives of the evaluation residues independently confirms the residue; its characteristic-zero interpretation uses the integral lifts described below.

| Certificate | Order | Recomputed determinant modulo 8388593 |
|---|---:|---:|
| N7 primitive D4 | 45 | 5863084 |
| N7 primitive D5 | 129 | 1914888 |
| N8 `(8,7,1,2)`, incoming | 29 | 359297 |
| N8 `(7,8,2,1)`, incoming | 1 | 18982 |
| N8 `(8,4,0,3)`, incoming | 23 | 2686799 |
| N8 `(7,5,3,2)`, incoming | 7 | 5022731 |
| N8 `(8,7,1,2)`, outgoing | 179 | 7585263 |
| N8 `(8,4,0,3)`, outgoing | 150 | 840976 |
| N8 `(7,5,3,2)`, outgoing | 69 | 7757910 |
| N9 `(9,9,1,0)`, outgoing | 5 | 4057461 |
| N9 `(9,6,0,1)`, outgoing | 22 | 2963108 |
| N9 `(8,7,3,0)`, outgoing | 1 | 6597539 |

**Seven factors.** The fresh `n7.py` run rebuilt all 45×80 = **3,600** entries of the D4 evaluation panel, including the selected 45-minor. The separate fresh `rank129-full.zip` run rebuilt all **16,641** D5 entries by direct CE insertion and checked them against the frozen differential-network producer. Its 129 row hashes, five code/input hashes, frozen producer hash, determinant and completed counters agree with the archived receipt. Neither replay resumed from an already-completed cursor.

These are maps on the same primitive quotient of the Heisenberg CE complex. Writing `C=A⊕ηA[-1]`, its differential is `D(a+ηb)=d_Aa−L b−ηd_Ab`, with `L=ω∧`. Symplectic wedge is injective in exterior degrees through six. Thus the kernel of `C→A/LA` is acyclic through degree seven, and comparison is an isomorphism in cohomological degrees through six, covering the degree-five calculation. The primitive dimensions in degrees 4,5,6 are **60,174,301**. The positive bounds **45+129=174**, together with `D5 D4=0`, exhaust the middle space. No completeness assertion for the selected source networks is needed for these lower bounds.

The 45-minor functionals lie on isotropic graphs. The replay constructs an integral lift of each of the 80 graphs and each adjoint input, checking isotropy and the seven G2 equations over the integers. The 129-minor uses signed sums of coordinate exterior evaluations. I separately implemented symplectic contraction on the exported degree-six functionals: **all 2,002** have exactly zero contraction. Consequently they annihilate `ω∧A`, even though their individual coordinate summands need not be isotropic. The integer Cartan adjoints in this coefficient evaluator satisfy the same G2 constraint. Both constructions therefore define characteristic-zero functionals on the required quotient.

I checked the use of the remaining seven-factor branches against the supplied row and coherent-map records. The complete p2-position-five inventory has nine branches. Besides the new scalar `45+129` calculation, the ordinary CE exclusions use `7+29=36`, `62+158=220`, `2+5=7`, `0+4=4`, `10+29=39`, and `1+2=3`. The residual type-four line in the middle of dimension 39 has the nonzero coherent cup

`-10936288174414693432879960162282493418805920/2064967106237904270648424739677176202789`

into the G line, with nonzero recoupling factor of magnitude `1/6`. The scalar `(4,8,0,0)` is a different branch, removed by its rank-one mixed-fermion d2. The earlier p0 line is killed by the nonzero physical first translation, and the p1-position-four row vanishes by the complete row audit, including its coupled rank-two coherent d2. These earlier physical/coherent maps are the explicitly identified imported certificates, not conclusions inferred from the new scalar minor. I reviewed their placement, comparison range, full-CE lifts and nonzero coefficients; I did not rerun every earlier leaf computation.

**Eight factors.** The replay reconstructed all **59,302** entries in the three selected outgoing minors: `179²+150²+69²`. The independent interpolation/total-alternation replay also reconstructed the smaller incoming and outgoing minors. Its derivative assembly includes both coefficient action and the central bracket. All eleven branches are exhausted:

| (k,T,h,i) | Incoming rank | Middle dimension | Outgoing rank |
|---|---:|---:|---:|
| (8,10,0,1) | 0 | 51 | 51 |
| (8,7,1,2) | 29 | 208 | 179 |
| (7,8,2,1) | 1 | 43 | 42 |
| (7,8,4,1) | 3 | 15 | 12 |
| (6,9,1,0) | 0 | 2 | 2 |
| (6,9,3,0) | 0 | 2 | 2 |
| (8,4,0,3) | 23 | 173 | 150 |
| (7,8,4,0) | 0 | 3 | 3 |
| (7,5,3,2) | 7 | 76 | 69 |
| (6,6,0,1) | 0 | 19 | 19 |
| (6,6,4,1) | 0 | 9 | 9 |

The upper bound is the independently checked character dimension and the actual CE square-zero identity. In particular, the coefficient vector fields commute: the bilinear form `ε⊗z` is symmetric because both factors are skew; the central generator acts trivially. Retaining the central bracket in CE still matters. Every positive modular minor is an evaluation of invariant polynomial cochains; the adjoint constraint has integral lifts because its seven relations have disjoint triples of skew entries and unit coefficients after division by two. These facts turn the exact finite-field ranks into characteristic-zero lower bounds, not numerical generic-rank guesses. All positions are at most three, inside the global isomorphism range.

**Nine factors.** The p0 position is negative. The other three sources have dimensions **5,22,1**, and the fresh smaller-map replay reconstructs their full square injection certificates with exactly those ranks and the residues in the table above. These positions are zero and one, so the global comparison applies. The calculation uses the physical CE model and invariant networks, not the historical column-rescaling kernel helper. This proves the three required injections and the nine-factor vanishing.

The entry-reconstruction programs and contraction tensors are supplied implementations. My character extraction, determinant elimination and additional symplectic-contraction check are new auditor code. This distinction is retained rather than calling the entire physical construction independent.

## R4. Ten through fourteen factors — verified

For `N=10,11,12,13,14`, the largest position on `p≤2` is respectively `-1,-3,-5,-7,-9`. Equivalently the coefficient weight is at most `19/2<N`.

For a closed element, let `p` be its lowest nonzero translation degree. The weight floor requires `p≥2N-17`, giving lower bounds `3,5,7,9,11`. The lowest equation is its closure under the translation-Koszul differential. Using the stated polynomial vanishing in translation degrees above two, choose a homogeneous primitive in translation degree `p+1` and subtract its full free differential. The other terms increase the lowest translation degree. At `p=11`, zero cohomology and the absence of exterior degree twelve imply that the closed component is zero. Thus the finite elimination proves the five required vanishings without extrapolating the orbit-comparison range. This uses Brandt's translation-cohomology theorem as the specified external input, not as a theorem newly proved here.

## R5. Symbols to action equivalence — verified

I checked the argument at the level of the **generated Euler quotient**, not merely values on a reduced generic shell. The needed inputs and deductions are as follows.

**Polarization and the actual Ward kernel.** At labelled valence n, a free Euler multiple is a kinetic image in one slot, and a divergence is multiplication by a component of total momentum. Thus the coefficient quotient is `Mbar=(⊠ M_i)/(f)`, where `f_μ=Σp_iμ`. This identification is right exact and does not assume that kernels commute with conservation. The lowest-valence Noether equation places the contact in the actual joint kernel `W_act⊂Mbar`, including the gravitino gauge direction. Independent ghost labels give the individual slot equations. Reductive Spin and finite graded-permutation averaging restore symmetry to polynomial preimages.

**One-leg input and punctured conservation.** The displayed kinetic resolutions give depths at least 9,9,7 for the graviton, gravitino and three-form Euler cokernels. Their Ward kernels have depths 2,2,4. For gravity the gauge-target cokernel has pieces `V` and `Λ²V` in momentum degrees zero and one: its relations `p_a u_b=−p_b u_a` imply `p_c p_a u_b=0` by three interchanges in characteristic zero. The gravitino cokernel is the spinor space at degree zero. The three-form uses the successive coordinate-Koszul images. The resulting low local-cohomology edges have maximal engineering weights 0, −1/2 and −3, respectively. I checked the shifts and the use of the actual kinetic/gauge resolutions in the article's classical and conservation appendices.

At a conserved point with m≥3 nonzero momenta, choose a common null reference with all nonsoft longitudinal coordinates `a_i` invertible. Eliminate the individual null equations and ten conservation coordinates. The remaining equation is

[
F=sum_{i<m}x_i^2/a_i+(y+sum_{i<m}x_i)^2/a_m-2delta,qquad
a_m=-alpha-sum_{i<m}a_i.
]

At the base point α=0. Some `a_i+a_m` is nonzero: if all were zero, their sum would give `(m−2)a_m=0`, impossible in characteristic zero with m≥3. Hence the coefficient `1/a_i+1/a_m` is a unit locally, and F is monic after scaling in a transverse coordinate. This proves the required flatness over the soft variables even when the nonsoft momenta are collinear.

For exactly two opposite nonzero legs,

[
F=x^2/a+(x+y)^2/(-a-alpha)-2delta,qquad
[x^2]F=-alpha/[a(-a-alpha)].
]

This coefficient need not be a unit or nonzero at the chosen point. It is nonzero in each relevant product domain. Each soft Ward factor is torsion-free over its null domain; each gauge image is torsion-free over its polynomial domain; Euler factors are extensions of these. External products remain torsion-free by tensoring injections into localized free modules over the ground field. Therefore F acts injectively on every required filtered piece. When testing a gauge-target cokernel supported at one soft origin, its finite filtration sets that particular momentum to zero, but an independent remaining soft leg keeps α nonzero. Thus quotienting by F preserves the two one-leg Ward sequences needed to impose the joint kernel successively. Six legs leave four soft spectators, exceeding the required two-soft threshold. A nonsoft free gauge block permits direct elimination of its eleven unconstrained momentum coordinates. These checks cover both W and M, and exactly one nonzero conserved leg is impossible.

**Origin regularity and the six-point endpoint.** Off the simultaneous origin, the preceding charts eliminate positive homology of the eleven-term conservation Koszul complex. Its positive homology is therefore finite length. Before conservation, `depth M≥7n` and `depth W=2n` for the direct sum of species. Starting at the left of the length-eleven complex, a finite-length kernel in a positive-depth module is zero. The depth lemma leaves successive cokernel depths at least `d−1,d−2,…,d−10`; the last positive homology is still excluded. Consequently conservation is regular for n≥6, and

[
operatorname{depth}_0ar W=2n-11,qquad
operatorname{depth}_0ar Mge7n-11.
]

The comparison kernel of `Wbar→W_act` is finite length and vanishes by positive depth. Its finite-length cokernel Q injects into `H¹₀(Wbar)` because `W_act⊂Mbar` has no origin-supported torsion. For n≥7 the depth is at least three, so Q=0 in all weights.

For n=6 the depth is only one. In the local-cohomology/Koszul double complex, total degree is `a−b` with `0≤b≤11` and `a≥12`. The only possible term at total degree one is **(a,b)=(12,11)**. Its coefficient is the product of six degree-two one-leg edges, followed by the Koszul shift **+11**. Their maximal engineering weight before the shift is zero (and a three-form leg contributes no degree-two edge). Thus `H¹₀(Wbar)_w=0` for **w>11**. This covers the action weight **14**, its first supersymmetry variation **29/2**, and every nonnegative rigid-ghost degree `14+g/2`. The sign of this shift is important: it is a chain resolution, unlike the horizontal form grading. No low-weight comparison or depth statement for supersymmetry cohomology is inferred.

**Generic physical detection.** Eliminate the last momentum. The conserved null scheme is the product of n−1 null cones cut by the nonzero equation `(Σp_i)²=0`. It is a Cohen–Macaulay hypersurface in a complete intersection. Project to the first n−2 cones, with sum K. For `K²≠0` the fibre is a smooth geometrically integral affine quadric of dimension nine. For nonzero null K it is still integral of dimension nine: the restricted quadratic form has a one-dimensional radical and a nondegenerate nine-dimensional quotient. At K=0 the fibre dimension becomes ten, but the base locus has codimension at least ten, since its last vector is determined by the others. Any proper base locus with K≠0 lowers the total dimension; the K=0 locus also cannot carry a component of the expected dimension. Hence there is only the component dominating the integral base. Generic smoothness and Cohen–Macaulay unmixedness give reducedness. The conserved scheme is therefore integral.

On the all-nonsoft open, Wbar is locally free over that scheme, so dense-open vanishing implies vanishing throughout that open. To exclude an invisible section on soft strata, choose any nonzero leg and eliminate ten total-momentum coordinates in its null chart. Before imposing its remaining null equation, the other leg variables are independent up to localization; their Ward factors have depth at least two in the ideal of any specified soft leg. The remaining equation is nonzero on their product domain and regular on the torsion-free external module. The local-cohomology exact sequence then gives depth at least one in each specified soft ideal after quotienting. No associated prime on the chart can contain such an ideal, so no section is supported on their finite union. At the simultaneous origin, `2n−11>0` removes the final possibility. This proves global vanishing of a Ward coefficient that vanishes on generic physical waves. It applies to the coefficient and its polynomial supersymmetry variation, not to a quotient of cycles by boundaries.

**Horizontal comparison and the leading contact.** The horizontal-first spectral sequence has only form degree eleven in the required positive-weight window. For n≥6, regularity of the eleven conservation equations already gives this concentration for the Ward product; the article's low-edge analysis also supplies the stated broader positive-weight range. The physical parameter-pair reduction identifies its remaining differential with the actual free rigid supercharge. Degree-zero supersymmetry has no incoming negative-ghost term. Therefore the kernel at action weight fourteen is the global `H¹¹(T_n)` used in the rigidity calculation.

After all lower **BV** valences have been aligned, the n-field difference at first order in the auxiliary square-zero coupling is a contact. There are no smaller difference vertices to sew. The local master identity, the free off-shell propagating contraction, and marked-edge cancellation give the tree Ward identity on generic conserved physical waves. A nonlinear endpoint insertion splits the other labels among at least two proper subtrees, so it has no external one-particle pole; amputation kills it in the fixed asymptotic frame. The surviving endpoint action is the sum of the fixed one-particle supercharges. The preceding coefficient detection promotes this generic identity to an equation in Wbar and hence in the actual Euler quotient. This uses the prescribed complete asymptotic multiplet and classical Ward/parameter reduction, not a converse to the selected natural-source construction.

**Valence and antighost induction.** For 6≤n≤14, R1–R4 give zero for this entire ghost-zero class space. For n>14, the Ward product has minimum coefficient weight at least n, and its homogeneous conservation quotient cannot create a lower-weight component. Thus in every remaining valence the action body is a sum of free Euler multiples and a divergence with polynomial multipliers. Its physical-antifield-linear canonical generator removes it. Subtract the full classical BV coboundary, retaining all higher-valence terms.

At that fixed valence the residual is a free ordinary BV cocycle with zero action body. For its lowest antighost component `a_k`, k>0, pure ghost number is k and `δa_k` is a divergence. A left Euler derivative with respect to each freely prolonged ghost annihilates the divergence and gives a strict positive-antighost cycle. Choose `δV_A=E^L_{c^A}a_k` using the free, ghost-independent strict Koszul–Tate splitting. Then

[
G_{k+1}=rac1ksum_A w_A(-1)^{|c^A|}c^A V_A,qquad
delta G_{k+1}equiv a_kpmod{d_H}.
]

Indeed `δ[(-1)^|c| c V]=c δV`, and integration by parts yields the weighted ghost Euler identity `Σw_A c^A E^L_{c^A}a_k≡k a_k`. The weights w_A are the positive pure ghost numbers, so the reducible form ghosts are counted correctly; commuting supersymmetry ghosts retain their actual even parity. This is a strict-to-relative argument with local ghost jets, not an Euler derivative in constant supersymmetry ghosts. Subtracting the full coboundary preserves closure and raises the first antighost degree. At valence n, antighost is bounded by 4n, and the free splitting preserves valence. The recursion therefore ends at that valence and establishes the induction hypothesis at n+1.

For the stationary statement itself, a closed difference in `F⁶T¹¹` has a closed lowest symbol `a_N`. R1–R4 give `a_N=d b_N`. Subtracting the full `D b_N` raises its lowest factor number and retains all induced higher symbols. Reductive invariants allow an invariant primitive in each finite coefficient space. The weight floor excludes degree-eleven terms beyond fourteen factors, so this induction terminates and proves `H¹¹(F⁶T,D)_wt 3=0`.

The formal ordinary generator is coefficientwise finite in jets and covariant after averaging. The intrinsic coordinate weights satisfy `weight+ghost number≥0`; at generator ghost number −1 this gives intrinsic weight at least one. Fixed engineering weight consequently bounds the derivative order of the resulting generator as well. Both the stationary factor induction and the ordinary valence induction subtract the **full** differential. Under the stated properness, locality and fixed-sector inputs, the claimed action equivalence follows.

## R6. Replay — verified

I extracted both packets into fresh scratch directories outside the release and ran with assertions enabled using CPython 3.12.14, NumPy 2.3.5, python-flint 0.9.0 and SymPy 1.14.0, plus Node for the separate 129-minor replay. `MEMO37_PRIME` was unset. I independently checked all **78** manifest entries in the original rigidity archive and all **10** in the rank129 archive before interpreting their results.

| Command, from the relevant private extraction | Final outcome |
|---|---|
| `python -B sizes.py` | Passed; complete inventory matched |
| `python -B n6.py` | Passed; four character multiplicities and rational minors matched |
| `python -B lift_n7.py` | Passed; 80 integral graph/adjoint lifts |
| `python -B n7.py` | Passed; all 3,600 entries; determinant 5863084 |
| `python -B archived_minors.py 8-7-1-2 8-4-0-3 7-5-3-2` | Passed; all 59,302 large-minor entries and their three determinants; 129-minor receipt/determinant check |
| `python -B independent_ce.py` | Passed; all 6,943 entries in 18 smaller positive minors |
| `python -B verify_rows.py` | Passed; archived-input hashes, N6 diagonals, N7 primitive rank exhaustion, every N8/N9 branch, and N10–14 empty rows |
| `node run.mjs` in `rank129-full` | Passed; all 16,641 entries independently differentiated; determinant 1914888; fresh receipt matches archived hashes |

Archive SHA-256 values:

- `rigidity-exact.zip`: `459df77412e3b060ee562a182b3d376797e45f0e0211b63980b183673d120e82`.
- `rank129-full.zip`: `8e4223421a2b33de8b6bba819fe46d54ffd55d98f54b3a4428226611a3d032ad`.

The new auditor code used Newton identities for the character counts, rational Gaussian elimination for the six-factor minors, modular elimination for the finite-field matrices, fraction-free Bareiss elimination for the seven-factor matrices, and direct exterior contraction for the primitive functionals. It imported no submitted Python or JavaScript computational routines. The latter check consumed the supplied exported functional list and independently tested its defining annihilation identity. The first-stage character/determinant program's SHA-256 was `d10960fed7d1de8e312964687a27b40697f2f16dc3db0680e80eac8872aa4c1a`; its results are retained in R1–R3. The resumed determinant/contraction program's SHA-256 was `a14be5dc08ed3a60559318129db245e03ed8e93b81a03f1741cef6f4a1266650`. The supplied entry-reconstruction programs were also inspected and run, with the shared physical tensors and earlier interfaces explicitly distinguished from new auditor implementations.

A documentation locator in REVIEW-TARGETS (ii) points to two `project/work/continuation-until-notice-2026-11-04/` notes that are not members of `rigidity-exact.zip`. This does not leave a mathematical gap here: the published article's conservation appendix supplies both the monic collinear sum-map argument and the horizontal-range proof, which I checked directly. The coefficient-comparison notes named under `references/` are present. The historical spinor-degree typo remains recorded under R1; no public source was changed.

## Assumptions and limits

1. The category is the stated characteristic-zero, local polynomial jet/formal-valence category around the fixed flat background, with the prescribed weights and asymptotic multiplet. No conclusion about convergence, nonlocal deformations, global flux sectors, or arbitrary superspace constitutive laws is audited here.
2. The physical one-leg modules, their normal and regular orbit identifications, relative duality, polynomial/global comparison ranges, and finite filtrations are imported as described in G3/G4 and the earlier register. The six-factor edge injectivity, lower-row exclusions, and seven-factor coherent attachments require their own accepted certificates.
3. Nonzero modular evaluation minors imply characteristic-zero lower ranks only after identification with actual rational/integral CE maps and valid lifts. Rank exhaustion also needs the exact character upper dimensions and the square-zero differential. The determinant computations alone do not supply those identifications.
4. R4 uses the stated eleven-dimensional translation-Koszul theorem. The ordinary-action implication additionally uses the actual generated Euler quotient, the one-leg depth and edge calculations, generic physical Ward identities, proper free Koszul–Tate resolution with freely prolonged ghosts and the reducible form tower, and alignment of all lower BV valences.
5. This is a completed audit of R1–R6 on those inputs. The historical spinor-degree typo is already corrected in the article and has no effect on the count or theorem. Earlier physical/coherent leaf certificates are identified dependencies, not silently claimed as newly reconstructed. Neither an all-order obstruction theorem nor arbitrary superspace constitutive-law uniqueness is inferred.
