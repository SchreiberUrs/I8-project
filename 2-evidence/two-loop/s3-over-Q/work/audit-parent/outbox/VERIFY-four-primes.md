# Four-prime verification for orientation 2

**Proved.** Four specified primes suffice for exact recovery of every one of the 262 raw orientation-2 rows. The independent integer bound is \(B=4783217051294004635153056990494\) with common denominator \(d=2417884094545920000\). The product exceeds \(2B\) by **10715925935142319727558559925841**. A fifth production run is unnecessary for this recovery. The exterior degree bound is valid, including the Kronecker-delta terms.

**Conditional.** Recovery requires complete, authenticated shape sums for orientation 2 at 67108859, 67108837, 67108819 and 67108777. This audit used frozen geometry and synthetic inputs only. Passing from the raw rows to the orientation-2 detector uses \(X_2/4\). Identification with a two-orientation observable additionally uses the separate orientation relation.

## Denominators

**Proved.** For \(m=L-1\), integrate over the ordinary spacing simplex with a slack coordinate for the zero prefix. A product of \(k\) components of \(Z=\sum_j s_j Q_j\) expands in integer coefficients because the prefixes are integral. The simplex integral of \(s^\alpha\) is \(\prod_j\alpha_j!/(m+k)!\). Thus the product integral lies in \(F(m,k)\mathbb Z\), where the numerator of \(F\) over \((m+k)!\) is the GCD of those factorial products over all compositions of \(k\) into \(m\) parts. For \(m=0\) the positive-degree products vanish and the constant mass is one. I computed the GCD by successively adjoining a spacing variable, using \(g(m,k)=\gcd_{j=0}^k j!g(m-1,k-j)\), initialized at \(g(0,k)=[k=0]\).

**Proved.** In expansion A an individual momentum slot on path \(a\) contributes its constant prefix, an own-path \((x_a-1)Z_a\), or a cross-path \(x_a Z_b\). Destination totals \(k_b\), off-diagonal totals \(u_a\), and diagonal totals \(h_a\) determine a term's rational factor, up to sign, as \(243\prod_b F(m_b,k_b)\mathbb E[x^{e+u}(1-x)^h]/4\), with \(e=5-m\). My enumeration inserted these choices one slot at a time. For the mixed moment it expanded \(1-x_a=x_b+x_c\) with positive binomial coefficients and evaluated the Dirichlet recurrence. This checks the replay's signed finite differences by a different calculation.

**Proved.** In expansion B the options are a prefix, \(-Z_a\), or \(x_a S\), where \(S=\sum_b Z_b\). More than six copies of \(S\) give zero before distributing them. More than six copies of any \(Z_b\) give zero after the distribution. The retained factors are \(243\prod_b F(m_b,k_b)\mathbb E[x^{e+n}]/4\), with \(n_a\) the number of common-source selections on path \(a\). A second slot enumeration counted destinations and common-source selections together. Their counts only increase, so the same degree cutoffs may be applied incrementally.

**Proved.** For each cap, each expansion supplies a common denominator for the same *whole integrated pattern*. If its value is \(z\), both \(d_A z\) and \(d_B z\) are integers. An integer Bézout combination gives \(\gcd(d_A,d_B)z\in\mathbb Z\). Only then take the LCM over caps, then over shapes. Integrality persists under the signs and sums in the raw row.

| [checked] Shape | Caps | Canonical placements | Positive mass | Shape denominator |
|---|---:|---:|---:|---:|
| 166 | 3 | 115,200 | 1/633600 | 2417884094545920000 |
| 256 | 4 | 230,400 | 1/1140480 | 2417884094545920000 |
| 346 | 4 | 230,400 | 1/1330560 | 1208942047272960000 |
| 355 | 3 | 184,320 | 1/3193344 | 2417884094545920000 |
| 445 | 4 | 207,360 | 1/3991680 | 1208942047272960000 |

**Checked.** All 18 per-cap pairs \((d_A,d_B)\) and their GCDs matched individually. Independent complementary-minor expansions of the integer Jacobians gave absolute value 243 on every contributing set partition. Distinct labels make reversal free and make exchange of the two equal nonempty paths free, also when composed with reversal. Dividing the ordering count by two or four yields the counts above. The maximum number of patterns per fixed vector position is four in every shape.

## Exterior degree and variance

**Proved.** In `theta_kernel.c:77–142`, B has two lower ends and supplies \(h_i a_j-a_i h_j\). Interior J uses one upper alternating symbol with two exposed upper ends and three covector arguments. A J hub has three upper ends and two covector arguments, one from each of paths 1 and 2 (zero-based). Sp is \(k_i v^j-\delta_i^j v(k)\), up to a momentum sign. Sm transposes the two exposed ends. Each BF term supplies one covector from its gamma path and an upper/lower identity between the gamma end and one of the two mu ends. An empty chain transmits the adjacent index unchanged. The endpoint test in `i8theta.py:67–84` and the contractions in `theta_kernel.c:150–170` pair only opposite variances.

**Proved.** Expand those two-term tensors but retain each epsilon as an alternating tensor. Eliminating deltas traces directed index lines. A line runs from an epsilon slot or the sole external vector to a single covector. In the Sp/Sm trace term the vector pairing is already made. A closed line of identities has trace 5 and consumes no covector. There is no pairing of two upper slots. Each pattern has five epsilons including hubs. Its expanded contraction is therefore an integer times five five-covector determinants and one vector/covector pairing. A given covector can appear once in each determinant and once in the pairing. A seventh copy forces a repeated determinant argument. The vanishing applies to the contracted alternating expression before its scalar components are integrated.

**Checked.** Independently propagating the endpoint types gave 40 patterns per shape and exactly eight momentum slots per pattern. Explicitly following the delta lines in all 25,600 expanded branches (5,120 per shape) gave five fully occupied alternating symbols and one vector pairing in each branch. No pure delta cycle occurred in these patterns. Its trace would be the harmless factor 5 just derived.

## Real bound and recovery

**Proved.** For \(s=(4,2,2,3)\) the covector map \(T(u,z)=(u-sz/2,5z)\) has determinant 5. Applying \(T^{-t}\) to the external vector preserves its pairing. The five determinants scale the already contracted numerator by \(5^5\). The integer Jacobian and integration measure remain those of the original computation. For each prefix \(Q\), the internal covector \(Q+y_a\) is \((1-x_a)(Q-Z_a)+x_a(Q+\sum_{b\ne a}Z_b)\). The first term in parentheses averages differences of prefixes, hence signed contiguous subset sums. The second averages sums of prefixes on disjoint paths. After the linear map, convexity bounds both by the same maximum subset norm.

**Checked.** An exact Gray-code walk visited all 1,024 subsets using doubled transformed momenta and found \(K^2=133/4\). Mask 511 attains the maximum (legs 0 through 8). The maximum product of the eight neutral squared areas was \(L=441365760\), computed from squared two-by-two minors on all released rows. The transformed charged form momentum is \((-s/2,5)\), its potential is \((e_q,0)\), and the vector is \((e_q,-s_q/10)\). The four upward-rounded roots at scale 20 are 2447492, 2433386, 2433386 and 2442438. Their sum divided by 20 gives \(C=4878351/10\).

**Proved.** B has operator norm \(\|h\wedge a\|\). Interior J is the skew matrix dual to the simple three-form \(h\wedge a\wedge k\), so its operator norm is at most \(K\|h\wedge a\|\). Sp/Sm has norm at most \(2K\|v\|\) by its two terms. The BF and J hub squared Frobenius norms are \(2(5-1)\|k\|^2\) and \(3!\|k_1\wedge k_2\|^2\). Cauchy–Schwarz on the two hubs and the tensor product of the three chain matrices gives a constant at most \(2(\sqrt8)^{2-j}(\sqrt6)^j\le16\), where \(j\) is the number of J hubs. There are eight internal momentum factors and nine external form areas. With positive mass \(\mathbb E[x^e]/(4\prod m_a!)\), the sum of mass times 243, placements, and maximum pattern count is exactly 648.

**Proved.** Consequently
\[
 |(X_2)_r|\le\frac{16}{5^5}(133/4)^4(4878351/10)\,648
 =\frac{123641603160476751}{62500}.
\]
Since \(d(X_2)_r\) is integral, flooring the scaled bound gives the stated \(B\). Trial division through the integer square root verified all four primes, and each has GCD one with \(d\). The product \(M_4=20282360037730328997864673906829\) exceeds \(2B=9566434102588009270306113980988\). Two admissible integers with the same residues differ by a multiple of \(M_4\) of absolute value at most \(2B\), forcing equality.

**Checked.** Fresh replay of the authenticated script reproduced the sealed JSON byte for byte. A separate driver exercised the actual `--recover` process with four synthetic collections in shuffled order. It checked every numerator and rational on 262 varied signed rows, including zero and both exact endpoints. Both \(B+1\) and \(-B-1\) were rejected, as were an incomplete declaration, a missing shape, a nonzero inactive orientation and a duplicate prime. The consumer accepts the legacy first-prime format and uses the second orientation slot in every shape. Completeness of real units and source provenance are external preconditions on its JSON summaries.

**Checked.** The source report digest is `4dbca22381338a155506231f20633a52b6dda4245b613878f68d142105087785`. The copied `four_prime_bound.py` digest is `7859704afe2e754a0aef019f54feb808079427b53de17f86f85a9b48607fe82b`, and the replayed certificate digest is `cc329f70b10dc2b52b7432c5acb9f2e0d2e696dd8784f11c49bf39226f2b5a9e`. Private audit evidence follows.

| [checked] Audit file | SHA-256 |
|---|---|
| `audit_four_prime_independent.py` | `c7ee4a51316ab99639fa255a052d33a4c8d38825a14895fc1bef82764de04595` |
| `verify_char0_bounds.py` | `bf7c984d2ad81c82092f4b041aee575c46b8c68e94a0b908bb1df407254eef86` |
| `four-prime-work/independent.json` | `cb7cca55f300acb00c0c4cb16eb98d38d8ad6f11623ab3c1779fc671b0b3bbec` |
| `audit_four_prime_cli.py` | `b6d7d473aaf84dc039ed4c47abaf1fe3ebef1ba57a2146e77df65183efe0e55c` |
| `four-prime-work/synthetic-CLI-checks.json` | `f89f675d74ac02244a9dcbb9837f7af0ea11e5484c567796e55ec3491c7401af` |
