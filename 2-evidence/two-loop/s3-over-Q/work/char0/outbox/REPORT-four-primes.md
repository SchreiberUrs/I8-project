# Four primes suffice for the full orientation-2 rows

**Proved.** The four primes 67108859, 67108837, 67108819 and 67108777 suffice for signed-integer recovery of all 262 orientation-2 rows from their complete, registered shape sums. The fifth prime is unnecessary for this proof. Write \(X_2\) for the raw orientation-2 sum before division by four or detector projection. For every row \(r\),
\[
 d=2417884094545920000,\qquad d(X_2)_r\in\mathbb Z,\qquad
 |d(X_2)_r|\le B=4783217051294004635153056990494 .
\]
The strict comparison is
\[
 2B=9566434102588009270306113980988
 <20282360037730328997864673906829=M_4 .
\]
The product is 2.12016 times the required threshold. The proof applies to the total of the five shapes and requires only their collected arrays. It does not depend on retention of individual work units.

**Checked.** The certificate uses only the frozen source, fixed input momenta and polarizations, and the four prime numbers. No production residue or expected coefficient entered the derivation or replay. The new common denominator is 6,435 times smaller than the earlier \(D_X\). The full scaled magnitude bound improves by a factor exceeding 11 million.

## 1. Two denominators for each pattern

**Proved.** Write \(m_a=L_a-1\) for the number of external labels on path \(a\), \(e_a=5-m_a\), \(Q_{a,j}\) for its successive integer prefix momenta, and \(Z_a=\sum_{j=1}^{m_a}s_{a,j}Q_{a,j}\). The \(s_{a,j}\) are spacing coordinates on the standard simplex, with an additional zero-prefix coordinate. Set \(S=Z_0+Z_1+Z_2\). The frozen transport offset on path \(a\) is
\[
 y_a=-Z_a+x_a S=(x_a-1)Z_a+x_a\sum_{b\ne a}Z_b .
\]
The \(x\)-measure is \(\frac14 x^e\) times the Dirichlet law with parameters \((1/2,1/2,1/2)\). The path measures are ordinary simplex volume. These representations give the frozen `path_moments` and `x_table` by the monomial integral formulas below.

**Proved.** The integral of any product of \(k\) chosen components of \(Z_a\) belongs to \(F(m_a,k)\mathbb Z\), where for \(m>0\)
\[
 F(m,k)=\frac{\gcd_{|\alpha|=k,\ \alpha\in\mathbb N^m}\prod_{j=1}^m\alpha_j!}{(m+k)!}.
\]
Expand each component in the integer prefix vectors and integrate each product of spacings. Each integral is \(\prod_j\alpha_j!/(m+k)!\). For \(m=0\), \(F(0,0)=1\) and a positive-degree product vanishes. This keeps repeated spacing factors that were lost in the earlier denominator estimate.

**Proved.** For each frozen vertex pattern define \(c_a\) to count momentum factors on path \(a\). An interior J, Sp or Sm contributes one occurrence on its path. A BF hub contributes one on its gamma path. A J hub contributes one each on paths 1 and 2 in the kernel's zero-based convention. Constant prefixes may replace any factor. Consequently the number of offsets taken from each path is bounded by \(c_a\), with \(\sum c_a=8\). All coefficients before integration, including external polarizations, are integers in this denominator calculation. All nonzero Jacobians have absolute value 243 on this fixture.

**Proved — expansion A.** Choose \(0\le o_a\le c_a\) offset factors originating on path \(a\) and distribute them among the three \(Z_b\)'s using \(y_a=(x_a-1)Z_a+x_a\sum_{b\ne a}Z_b\). If \(r_{ab}\) counts the origin/destination pairs, put \(k_b=\sum_a r_{ab}\) and \(h_a=r_{aa}\). Each integrated term, including its Jacobian, is an integer multiple of
\[
 243\prod_b F(m_b,k_b)\,
 \frac14\mathbb E\!\left[x^{\,e+o-h}(x-1)^h\right].
\]
Its reduced denominator divides the LCM of the denominators of these rational numbers over all admissible distributions. Call that LCM \(d_A(m,c)\). All multinomial multiplicities are integers. The code computes the signed mixed moment by finite differences from \(\frac14\mathbb E[x^t]=\prod_a(2t_a-1)!!/[4(2|t|+1)!!]\).

**Proved — exterior degree bound.** Every scalar numerator summand can be written as a product of five five-covector determinants and one vector/covector pairing, times an integer. In the frozen tensors, B has two lower endpoints and contributes two covectors. Interior J has two upper endpoints and one alternating five-index tensor. Each J hub has three upper endpoints and one alternating tensor. Sp/Sm supplies the sole external vector and one momentum, with its second summand carrying a Kronecker delta. A BF hub supplies one covector and a Kronecker delta. Endpoints of paired edges have opposite variance. Expanding B and Sp/Sm and eliminating the deltas connects each free upper slot to a covector. A closed delta trace, if present, is an integer. There are exactly five J vertices counting hubs, as verified for every pattern. The five alternating contractions and the external vector account for all upper slots. Consequently an individual term with more than six copies of the same covector vanishes. One copy can occupy the external vector pairing and at most one copy can occupy each determinant.

**Proved — expansion B.** Expand instead in \(y_a=-Z_a+x_aS\). Choose \(n_a\) factors of \(x_a S\) and \(v_a\) factors of \(-Z_a\), with \(n_a+v_a\le c_a\). When \(|n|>6\), the term with this selection already vanishes by the exterior degree bound, before expanding \(S\). Otherwise expand its \(|n|\) copies of \(S\) into destinations counted by \(t_b\), \(\sum t_b=|n|\). The resulting \(Z_b\)-multiplicities are \(k_b=v_b+t_b\). A term with any \(k_b>6\) again vanishes, this time after expanding \(S\). Thus a second common denominator \(d_B(m,c)\) is the LCM of the reduced denominators of
\[
 243\prod_b F(m_b,k_b)\,\frac14\mathbb E[x^{\,e+n}]
\]
over the surviving selections. Both restrictions follow from repeats of an identical covector inside an alternating determinant. They do not assume cancellation between independently integrated patterns.

**Proved.** Both integers clear the same entire pattern value, including its integer prefix and external factors. Bézout's identity then shows that \(\gcd(d_A,d_B)\) clears it. Take this GCD for each pattern cap, then take LCMs over caps and shapes. Interchanging those operations can discard part of the improvement.

| Shape | Canonical placements | Maximum patterns per vector slot | Positive integral mass | Common denominator after the GCDs |
|---|---:|---:|---:|---:|
| 166 | 115,200 | 4 | \(1/633600\) | 2417884094545920000 |
| 256 | 230,400 | 4 | \(1/1140480\) | 2417884094545920000 |
| 346 | 230,400 | 4 | \(1/1330560\) | 1208942047272960000 |
| 355 | 184,320 | 4 | \(1/3193344\) | 2417884094545920000 |
| 445 | 207,360 | 4 | \(1/3991680\) | 1208942047272960000 |

**Checked.** The replay checks the five-J and eight-momentum counts, enumerates every cap, and gives both denominator witnesses and their GCD for each in `FOUR-PRIME-BOUND.json`. It enumerates the \(10\times10\) integer determinants for all unordered path assignments by fraction-free elimination. All nonzero absolute values are 243. Permutations on each path preserve absolute value. Simultaneous reversal, and exchange of equal-length paths where applicable, give free orbits of size two or four on these distinct labels. The released positive mass is \(\mathbb E[x^e]/(4\prod_a m_a!)\). The sum of canonical count times 243 times maximum patterns times mass is exactly 648. Taking the LCM of the right-hand column gives the stated \(d\).

## 2. A simultaneous real bound after changing covector coordinates

**Proved.** Write \(s=(4,2,2,3)\) for the sum of the eight neutral four-momenta. On covectors \((u,z)\in\mathbb R^4\times\mathbb R\), use
\[
 T(u,z)=(u-sz/2,\,5z),\qquad \det T=5.
\]
Transform the external vector by \(T^{-t}\). Each five-covector determinant in section 1 acquires \(\det T\) and the pairing is invariant. The transformed scalar integrand is therefore \(5^5\) times the original one. The integral measures stay fixed and the Jacobian 243 is taken in the original coordinates. This change of coordinates is used only for the real bound.

**Proved.** Each transformed internal momentum \(T(Q+y_a)\) has norm at most \(K=\max_I\|\sum_{j\in I}Th_j\|\), the maximum over subsets of the ten external momenta. Indeed
\[
 Q+y_a=(1-x_a)(Q-Z_a)+x_a\left(Q+\sum_{b\ne a}Z_b\right).
\]
The first parenthesis is a convex combination of signed contiguous path sums. The second is a convex combination of subset sums using disjoint paths. The bound also holds for either overall sign. Enumeration of all 1,024 subsets, after multiplying each transformed vector by two for exact integer arithmetic, gives \(K^2=133/4\).

**Proved.** The integrand bound from the original report now applies in the transformed Euclidean coordinates. The B operator norm is \(\|h\wedge a\|\); the interior J operator norm is at most \(\|h\wedge a\|K\), by simplicity of the three-form and its dual in dimension five. Sp/Sm has norm at most \(2K\|v\|\) by its two terms. The BF and J hub Frobenius norms are bounded respectively by \(\sqrt8 K\) and \(\sqrt6 K^2\). Contracting the two hubs against the three chain matrices costs at most the product of these norms. With eight momentum factors in total the resulting bound is \(16K^8\|v\|\prod_{\rm forms}\|h\wedge a\|\) in transformed coordinates.

**Checked.** The neutral covectors are unchanged by \(T\). The maximum on the 262 tests of the product of the eight neutral squared areas is \(L=441365760\). The charged form has momentum \((-s/2,5)\) and potential \((e_q,0)\); the transformed charged vector is \((e_q,-s_q/10)\). A rational upper bound for the product of all nine areas and the vector norm, summed over the four \(q\)'s, is
\[
 C=\frac1{20}\sum_{q=1}^4
 \left\lceil\sqrt{L(100+\|s\|^2-s_q^2)(100+s_q^2)}\right\rceil
 =4878351/10 .
\]
Only integer square roots and upward rounding are used.

**Proved.** Undoing the five determinant factors and summing the positive masses gives, on every row,
\[
 |(X_2)_r|\le \frac{16}{5^5}\left(\frac{133}{4}\right)^4
 \frac{4878351}{10}\,648
 =\frac{123641603160476751}{62500}.
\]
Multiplication by \(d\) and rounding down is valid because \(d(X_2)_r\) is an integer. This gives \(B\) on the first page. All four primes are distinct, prime and coprime to \(d\).

## 3. Recovery and audit

**Proved.** For each good prime sum the registered orientation-2 slot over all five shapes and multiply by \(d\bmod p\). The centered CRT representative is the only integer in \([-B,B]\) consistent with the four residues, because the difference of any two candidates would be a multiple of \(M_4>2B\). A representative outside this interval fails the certificate. Divide by \(d\) to obtain the 262 raw rational rows, and by four for the orientation-2 detector input. The fixed rational detector may then be applied exactly. The reported exchange theorem transfers this detector reading to the full signed convention.

**Reported.** FOLLOWUP-005 records approval for prime 67108819. This certificate establishes that coverage through 67108777 is mathematically sufficient. A fourth production run and any launch decision remain with the controller.

**Checked.** The replay script is `work/char0/four_prime_bound.py`, SHA-256 `7859704afe2e754a0aef019f54feb808079427b53de17f86f85a9b48607fe82b`. Its exact certificate is `work/char0/outbox/FOUR-PRIME-BOUND.json`, SHA-256 `cc329f70b10dc2b52b7432c5acb9f2e0d2e696dd8784f11c49bf39226f2b5a9e`. The script pins the frozen Python, C and input-array hashes and executes only the frozen pattern definitions. Default replay includes signed CRT endpoints, an out-of-bound rejection and synthetic 262-row collections with the registered format and orientation conventions. It never opens a production collection. Two exact replays gave identical receipt bytes; the final numerical replay used under five process CPU-seconds.

**Checked.** From the private `work/char0` directory, reproduce the receipt and verify both seals as follows.

```bash
set -euo pipefail
one() { nice -n 19 taskset -c 0 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 "$@"; }
one sha256sum -c outbox/FOUR-PRIME-VERIFY.sha256
one python3 -B four_prime_bound.py | one cmp - outbox/FOUR-PRIME-BOUND.json
(cd outbox && one sha256sum -c COMMIT-four-primes.txt)
```

**Proved / checked.** Once four complete authenticated collections exist, the following separate entry point reads their final JSON summaries. The operator verifies the four collection manifests and unit coverage as in the sealed run plan. The script recomputes the bound, validates the prime, format, completeness and orientation declarations, and emits exact raw rational rows. The original `check_projection.py` retains its older conservative threshold. Its fixed detector can consume the recovered rational rows by the formula in the original report. The new consumer was tested on synthetic collections only.

```bash
one python3 -B four_prime_bound.py --recover "$R1" "$R2" "$R3" "$R4"
```
