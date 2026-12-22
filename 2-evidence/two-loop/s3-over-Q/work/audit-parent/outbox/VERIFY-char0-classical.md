# Verification of the rational classical source

**Proved.** On all 262 released ten-leg tests, the determinant-normalized quintic sewn with the four specified rational seven-leg graph blocks gives \(S_{1,r}=-4P_r\) and \(S_{2,r}=4P_r\). Thus \((S_{2,r}-S_{1,r})/8=P_r\) over \(\mathbb Q\) on every row. Each sewing order contributes \(-2P_r\) in orientation 1 and \(+2P_r\) in orientation 2. The full replay reproduced every row of the sealed certificate.

**Conditional.** Identifying the reconstructed seven-leg polynomial with the physical current on arbitrary rational waves also uses the positive order-two existence and ambient-space identification cited in the seven-current archive. The finite identities above hold directly for the explicit polynomials and fixture. The archive states its model assumptions in `20261116T141606Z-complete-v2.md`. The loop coefficient plays no role.

## Quintic normalization

**Proved.** With the ordered unit volume, the one-form block is \(\det[h_j(x_i)]\det(h_1,h_2,h_3,h_4,a)\). For each nonzero momentum the four allowed vector testers span its annihilator, and the four potential representatives span the quotient by its line. At a full-rank conserving six-leg frame the first five momenta form a basis, with the sixth fixed by conservation. The canonical calculation therefore tests all \(4^6\) polarization coordinates of each multilinear differential. The vector differential \(\delta_V\) vanishes in the one-form equation. In the three- and five-form equations the two pieces cancel, with respectively 272 and 576 nonzero coordinates on each side. These nonzero coordinates force the relative multipliers of the three explicit blocks to agree over \(\mathbb Q\), so the leading normalization fixes all three.

**Proved.** Under a common change of covector basis \(M\), with the dual action on vectors, the one-, three-, and five-form scalar formulas have determinant weights 1, 2, and 3. The form-pair bracket adds precisely one determinant when it inserts the volume-dual vector from two forms. Hence both terms in each differential transform with the same weight. The canonical calculation covers the full-rank conserving orbit. On the ordinary nonzero-momentum locus the polarization spaces have constant rank, so polynomiality extends the identity to lower-rank conserving frames there. The five-leg permutation and gauge checks use the analogous rank-four frame.

**Checked.** I compared the explicit quintic against the independent four-creator recursion in the private release transcription `S0/quintic_release.py`, using its `open_at` operation. All 1,024 basis coordinates in each of the three sectors agreed on each of two frames, including a change of basis of determinant −2. All three sectors had nonzero coordinates. After accounting for the factor of two used to keep each transported vector integral, the three determinant weights agreed exactly. The comparison used no ten-leg row or modular readout.

## Seven-leg rational lift

**Proved.** In the vector-pair part of the rooted equation the archive and twisted conventions differ by one shuffle sign. In the mixed part their potentials differ by \((x\cdot a)(h_v+h_f)\), which represents zero at the merged momentum, and their shuffle signs are opposite. Their leading source is the same signed sum over the 35 choices of four out of seven vectors. Consequently the archive's positive rooted equation has the twisted normalization \(\delta_V C_{7,1}=-B(C_{5,1},C_{5,1})\). In the upper adjacent-charge map the twisted insertion has the opposite shuffle sign. In the lower map, moving the archive's appended vector to the front contributes the same \((-1)^v\) as its insertion sign. Thus the twisted equation reads \(U c_b=L c_{b-2}\). These comparisons fix the signs before any row comparison. The source formulas are in the archived `measure.py` (lines 109–146) and `ward.py` (lines 45–66), and in the twisted `stages/cochains.py` and `night/ward_seven.py`.

**Checked.** I verified the dimensions of both blocks of every equation, multiplied the rectangular integer matrices by the supplied numerators, and cleared the positive denominators. All 1,299 residuals vanished, and each right-hand side had nonzero entries. Using the archived wave generator and an independent determinant implementation, I also regenerated all 97 rooted right-hand sides from their 35 signed quintic self-sewings. I extracted the specified square minors in the exact row order in the receipt and evaluated their determinants by reverse elimination on their transposes, including swap signs.

| Forms | Exact equations | Columns | Minor mod 1009 | Minor mod 1013 |
|---:|---:|---:|---:|---:|
| 1 | 97 | 67 | 917 | 459 |
| 3 | 615 | 585 | 321 | 734 |
| 5 | 527 | 497 | 500 | 412 |
| 7 | 60 | 31 | 870 | 160 |

**Proved.** A nonzero residue of an integer determinant proves the determinant is nonzero over \(\mathbb Q\). The rooted block is injective, and once it is fixed each succeeding block has a fixed right-hand side and an injective upper matrix. This proves uniqueness in the supplied graph coordinates. The coefficients satisfy the equations as rational numbers. The direct controls also reproduced 40 Ward zeros and the nonzero rooted cancellation \(59507504944384-59507504944384=0\).

## Rows, controls and integrity

**Checked.** The audit started with fresh source copies, an empty batch directory, the complete 12-member source manifest, and a new build of the C kernel. All 1,180 graph orbits were regenerated, and their packed bytes matched. The new cochain receipt matched the sealed file byte for byte. The 262 eight-leg frame arrays also matched the original D9 binary in row order. The comparison used the rational `physical_rows` column from `d9-mixed-result.json`.

**Proved.** Pairing a transverse open quintic with a seven-leg vector slot sums the dual-basis contraction by linearity. In the opposite order the open quintic is a potential class at the paired momentum, and inserting the internal vector first crosses the exterior vector once. This yields the minus sign in the optimized opening. There are 126 and 84 respective form splittings per charged polarization. The finite input bounds protect the NumPy opening operations. In particular, the four-form opening is bounded componentwise by \(6\cdot6144\cdot122880^2<2^{50}\), and the three-form opening by \(3\cdot640\cdot122880^2<2^{50}\). The largest inner-momentum component is at most 16, so even a five-component transversality dot product is below \(2^{57}\). The C kernel checks intermediate products and sums, and coefficient accumulation uses Python integers.

**Checked.** Recomputed all 1,048 individual sewing fractions, all 524 orientation totals, and the signed result on each of the 262 rows. The rational row payloads were exactly equal to the sealed payloads. A one-row cyclic shift passed on zero rows. The older modular record was read only at verification, after sewing. A separate full evaluation of row 0 retained the four dual-basis terms per splitting, used the four-creator quintic opening and a largest-component chart, and reproduced both sewing orders in both orientations. On that row \(P_0=-12873/5\).

**Checked.** The fresh row sewing took 355.126 process CPU-seconds on one core at niceness 19, versus 338.076 reported for the original run. The replay made 65,240 five-form and 112,676 seven-form evaluations, with zero graph fallbacks and no feature overflow. Both control receipts matched after excluding timing fields.

**Checked.** The following SHA-256 digests identify the inputs and audit evidence. Relative paths for audit files start in `work/audit-parent`. The sealed copies are under `classical-sealed-inputs`. The fresh row file also records its own timing and cochain path.

| File | SHA-256 |
|---|---|
| `Seven-current input archive` | `f0048232512008cf8642fec815a5cb10b1135015799cf8174703dba0340da6f1` |
| `classical-sealed-inputs/REPORT-char0-classical.md` | `ec23eacd588f15d7e4365ffaa043263afc5a946c1e1948d8cea24b29bbe7bad7` |
| `classical-sealed-inputs/CLASSICAL-VERIFY.sha256` | `119fd5cdd1518bd3f0b0fb00be1cdf7b7505b350ba7facb9fa81998b6b826d9c` |
| `outbox/CLASSICAL-COCHAINS.json` | `f89fdc4760cc5370349ce13dd8156c64d4fbfaa88914d304fad9e6f46c1f826d` |
| `classical-sealed-inputs/outbox/CLASSICAL-ROWS.json` | `65ae0e23aaada83612fddf03024f503a471351231a2ad6ff558cab1f179f30de` |
| `outbox/CLASSICAL-ROWS.json` | `f2aa48f8ccee7ddd569f38da0d147b3d289bac81fe6adbec219286810b119916` |
| `classical-sealed-inputs/quintic_release.py` | `dc4519eb2aa588de7418f71bc3fef8801cfa3dde0472e48d000daee1b76a2ec7` |
| `verify_independent_classical.py` | `20734cb4e758c5af713620ca460436886492782b0b49b4f2ea3b6f613d8292c0` |
| `independent-char0-classical.json` | `4529f03582cc19c9d828ad4a8b9c1e9175a0b5b57024fa39dcdcc74b87679ee0` |
| `replay-char0-classical.log` | `7ac3f7e802a3e74410c56778cebed3d45f1c71d1a5c557c2cc146b2cb553494b` |

**Checked.** The command transcript is `replay-char0-classical.log`. After replaying the authenticated seven programs following the source report, `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 nice -n 19 taskset -c 0 python3 -B verify_independent_classical.py` repeats the supplementary audit from this folder.
