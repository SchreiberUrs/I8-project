# Classical third-order source on the 262 released rows

**Proved.** For each of the 262 released tests, the rational third-order source sewn from the determinant-normalized quintic and the seven-leg orbit sums specified below equals the released rational entry \(P_r\). In the registered order the orientation totals are \(S_{1,r}=-4P_r\) and \(S_{2,r}=4P_r\). Thus \((S_{2,r}-S_{1,r})/8=P_r\). In fact the two summands \(B(C_5,C_7)\) and \(B(C_7,C_5)\) each give \(-2P_r\) in the first orientation and \(2P_r\) in the second. The certificate retains the four exact fractions and both totals for every row.

**Checked.** The one-core sewing took 338.076 process CPU-seconds. The row data, coefficients, verification programs and controls are authenticated below. All normalizations were fixed before comparing a ten-leg row. The previously known modular answer and the released rational column enter the final comparison only. The loop detector and the value of its coefficient play no part in this calculation.

## Independent quintic normalization

**Proved.** Write \(h_i\) for momentum covectors, \(x_i\) for vector polarizations with \(h_i(x_i)=0\), and \(a_i\) for potentials modulo \(h_i\). Use the ordered unit volume and \(\langle *(u_1\wedge\cdots\wedge u_4),v\rangle=\det(u_1,u_2,u_3,u_4,v)\). The leading block with four vectors is \(\det[h_j(x_i)]_{i,j=1}^4\det(h_1,h_2,h_3,h_4,a)\). This fixes the scale. For the other two blocks open the last leg. On four exterior legs put \(n=*(h_1\wedge\cdots\wedge h_4)\) and \(r_i=\langle n,a_i\rangle\) for form legs. The following expressions have the same normalization.

| Sector | Open expression and final contraction |
|---|---|
| **Proved.** Five forms | \(\sum_{i<j}*(h_i\wedge a_i\wedge h_j\wedge a_j)\prod_{k\notin\{i,j\}}r_k\), paired with the last potential. |
| **Proved.** Three forms | With the first exterior vector \(x\) fourth, use \(\sum_{i=1}^3[h_i\,a_i(x)-a_i\,h_i(x)]\prod_{k\in\{1,2,3\}\setminus\{i\}}r_k\), paired with the last vector. |

**Proved.** The relative signs follow by evaluating \(\delta_V C_b+\delta_F C_{b-2}=0\) at the conserving six-leg frame \(h_1,\ldots,h_5=e_1,\ldots,e_5,\ h_6=-\sum e_i\). In each slot the code takes a basis of four allowed vectors or four potential classes. Multilinearity makes all \(4^6\) tensor coordinates exhaustive there. For \(b=1\) the vector differential vanishes. For \(b=3,5\) the two separate terms are nonzero on 272 and 576 coordinates respectively and cancel on every coordinate with signs \(+,+\) relative to the leading block. The homogeneous determinant formulas transform under a common change of basis with weight \((b+1)/2\) in sector \(b\), and \(\delta_F\) contributes one volume contraction from the lower sector. Thus both terms transform with the same weight. All full-rank conserving six-leg frames lie in that change-of-basis orbit. Polynomiality extends the identity on ordinary nonzero-momentum wave data. The same rank-four five-leg orbit argument, using all \(4^5\) coordinates per condition, verifies symmetry in the form slots, alternation in the vector slots, and vanishing when a form potential is replaced by its momentum. See `classical_five.py` and `classical-work/direct-controls.json`.

## Rational seven-leg orbit sums

**Checked.** `outbox/CLASSICAL-COCHAINS.json` gives all four ordered graph lists, their signed integer numerators over a positive denominator for each block, their packed-word hashes, and the actual pivot row indices. In charge block \(b\), evaluate \(C_{7,b}=\sum_g n_{b,g}G_g/d_b\). The `graphs.py` in the authenticated seven-current archive defines \(G_g\) by products of signed five-minors and one tester contraction per vector. It alternates vector slots, symmetrizes form slots, and exterior-antisymmetrizes the marked momentum and potential. The graph control regenerated all 1,180 packed orbit sums from the graph lists, checked multiplicities before narrowing to signed 16-bit storage, and matched their bytes in all four sectors.

**Proved.** The scale and the phase in the twisted convention follow from the defining equations. In the rooted one-form equation the archive's vector-pair shuffle \((-1)^{i+j}\) and the twisted shuffle \((-1)^{i+j-1}\) have opposite signs with the same bracket. For a vector-form pair the archived potential \((x\cdot h_f)a+(x\cdot a)h_v\) and the twisted potential \((x\cdot h_f)a-(x\cdot a)h_f\) differ by a multiple of the merged momentum. Their shuffle signs are opposite. Thus the archive's rooted differential is the negative of the twisted one. The right-hand side consists of the same 35 signed sewings of two leading determinant blocks. The archived positive equation therefore fixes \(\delta_V C_{7,1}=-B(C_{5,1},C_{5,1})\) in the twisted convention.

**Proved.** Denote the archived upper and lower charge operations by \(U,L\). For the vector-to-form operation both conventions insert \(-\iota_x\beta\), but the twisted shuffle \((-1)^{i+1}\) reverses the archived \((-1)^i\) with zero-based indices. For the form-to-vector operation the archive appends \( *(\beta\wedge h\wedge a)\) after \(v\) vectors with sign \((-1)^v\). Alternating that vector to the front gives precisely the twisted insertion. The twisted Ward equation is consequently \(-UC_{7,b}+LC_{7,b-2}=0\). The archived `v2-coefficients.json` has this phase. The raw unit-current coordinates have relative phases \(+,-,+,-\) at \(b=1,3,5,7\). The two D9 packed word files agree with the corresponding archived words. D9's five-form coefficients equal the identified five-form block and its seven-form coefficients are the negative of the identified seven-form block. These sign comparisons do not use \(P\).

| Forms | Defining equations checked exactly | Rational coordinates | Selected minor modulo 1009 |
|---:|---:|---:|---:|
| 1 | 97 | 67 | 917 |
| 3 | 615 | 585 | 321 |
| 5 | 527 | 497 | 500 |
| 7 | 60 | 31 | 870 |

**Proved.** `classical_cochains.py` verifies the archive's member manifest, checks all 1,299 equations by integer cross-multiplication, and recomputes the four displayed nonzero minors on the selected rows in pivot order. Each upper matrix is injective over \(\mathbb Q\). The rooted source fixes the first block, and the already fixed preceding block determines the right-hand side of each successive block. This identifies a unique solution in the listed graph coordinates. Neither modular reconstruction of coefficients nor agreement with the ten-leg output is required.

**Checked.** Direct evaluation on fresh integer frames gives 40 exact Ward zeros across the ten elementary two-forms and four charge sectors. The two sides are separately nonzero on 10, 10 and 9 of the ten axes in the mixed sectors. On a separate eight-leg frame the twisted differential is \(59507504944384\) and the independently constructed rooted quintic square is its negative.

**Conditional.** Identification with the full off-fixture current of the audited model uses the seven-current archive's positive order-two existence and ambient-space identification. Given that input, any genuinely normalized solution lies in these graph coordinates, obeys the identifying equations, and must equal the unique rational solution above. The finite matrix proof fixes the explicit polynomial candidate and the ten-leg computation proves its finite row identity. The 40 additional Ward tests are checks. The archive states its existence dependency in `20261116T141606Z-complete-v2.md`.

## Exact sewing and independent comparisons

**Proved.** In each orientation take the four registered charged polarizations and sum all eligible form subsets. For \(B(C_5,C_7)\), choose 4 of 9 forms (126 choices). The opened quintic is transverse to the sum of their momenta; insert it as the first vector in the five-form seven-leg block. For \(B(C_7,C_5)\), choose the 6 of 9 forms on the seven-leg side (84 choices). Open the quintic on the other three forms and the exterior vector. Moving the internal vector from the first to the last vector slot of this quintic contributes a minus sign. The dual-basis contraction is evaluation on the opened polynomial, by multilinearity and transversality; pure-gauge potentials and zero openings contribute zero. These two subset sums, the four charged coordinates and the orientation order are implemented in `classical_rows.py`.

**Checked.** On the fixture the absolute values of all exterior components are at most 4. A four-column cofactor is bounded by \(24\cdot4^4=6144\), so each exterior \(r_i\) is bounded by 122,880. The four-form opening has component size at most \(6\cdot6144\cdot122880^2<2^{50}\). Each bracket in the three-form opening is bounded by 640, so that opening is also below \(2^{50}\). The subsequent componentwise products with an inner momentum (each component at most 16) and transverse dot products fit signed 64-bit arithmetic. The C evaluator checks its minor and contraction arithmetic for overflow, and credits a flagged graph to an arbitrary-precision recomputation. Outer rational coefficients, signed accumulated graph sums and fraction comparisons use Python integers. There were 65,240 calls to the five-form seven-leg block and 112,676 calls to the seven-form block. All feature checks passed and zero graph sums needed the fallback.

**Checked.** `verify_classical_rows.py` enforces exactly the indices 0 through 261, both orientation equations and all four component equations against the independent `d9-mixed-result.json`. The released rational column has denominator LCM 10. As a spot check at row 0, \(P_0=-12873/5\), \(S_{1,0}=51492/5\), and \(S_{2,0}=-51492/5\). All totals and component sums reduce to the older classical record at 2147483629. A cyclic shift of the released column passes on zero of the 262 rows.

**Forecast and checked cost.** Five pilot rows (0, 57, 131, 201 and 261) took 6.844 CPU-seconds. The recorded forecast before the full calculation was 358.6 CPU-seconds, with a 20 CPU-minute allowance, under the eight-CPU-hour limit. Completed sewing took 338.076 CPU-seconds, or 339.547 with recorded batch setup excluding pilot setup. Direct controls took 8.616 CPU-seconds and graph recompilation 3.994. All calculations used a single CPU at niceness 19.

## Integrity and replay

**Checked.** SHA-256 of the archived `20261116T141606Z-seven-current.zip` is `f0048232512008cf8642fec815a5cb10b1135015799cf8174703dba0340da6f1`. The exact row receipt also records the hashes of the frame array, released classical column, previous modular comparison and cochain receipt.

| SHA-256 | File in outbox |
|---|---|
| `f89fdc4760cc5370349ce13dd8156c64d4fbfaa88914d304fad9e6f46c1f826d` | `CLASSICAL-COCHAINS.json` |
| `65ae0e23aaada83612fddf03024f503a471351231a2ad6ff558cab1f179f30de` | `CLASSICAL-ROWS.json` |
| `119fd5cdd1518bd3f0b0fb00be1cdf7b7505b350ba7facb9fa81998b6b826d9c` | `CLASSICAL-VERIFY.sha256` |

**Checked.** From the private `work/char0` directory, `sha256sum -c outbox/CLASSICAL-VERIFY.sha256` verifies the receipts, forecast, controls and seven replay source files. To replay from scratch, use a fresh copy at the same level in a private workspace with the same read-only input tree, create `inbox`, `outbox` and an empty `classical-work` directory, and use the commands below. The new row receipt includes fresh timing samples; compare its `rows` field exactly. The batch driver resumes any already completed groups.

```bash
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p inbox outbox classical-work
one() { nice -n 19 taskset -c 0 "$@"; }
TMPDIR="$PWD/classical-work" one gcc -O3 -std=c11 -Wall -Wextra -fPIC -shared classical_kernel.c -o classical-work/classical_kernel.so
one python3 -B classical_cochains.py
one python3 -B classical_rows.py pilot.json 0 57 131 201 261
one python3 -B classical_batch.py 0 48
one python3 -B classical_batch.py 48 100
one python3 -B classical_batch.py 100 152
one python3 -B classical_batch.py 152 208
one python3 -B classical_batch.py 208 262
one python3 -B verify_classical_rows.py
one python3 -B classical_controls.py
one python3 -B classical_controls.py graphs
```
