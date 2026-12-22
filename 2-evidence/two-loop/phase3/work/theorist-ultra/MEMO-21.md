# Memo 21. A labelled two-loop Pauli junction on the released one-gravitino lift

20 November 2026. On the first of the 231 nonzero hard-centre covector fixtures, for one four-plus-four partition, trace axis zero, and the released rigid ghost, I obtain
\[
                 \boxed{2115165114829/21999106483200}
\]
for the Pauli action cubic sewn to the quadratic-gravitino SUSY transformation. Both simplex integrations and all \(120^2\) ordering pairs are included. This is a contribution to the direct local tensor with the external ghost at the central transformation, in the stripped units of Memo 13. The Lorentz exchange below gives the other charged orientation exactly. The result is a single sector of a single partition and polarization; the sum of the other junctions, the other external-ghost placement and the lower matching remain open. In particular this is not a value of the normalized detector.

## Data and integral

Use hard_centre.row(0,0,0), including the actual stripped upper \(C_8=e_1e_2e_3/32\) and the 28-component gravitino at label 9. Keep all ten momenta as released. Use the rigid exterior top \(\xi=e_0e_1e_2e_3e_4\), corresponding to the released vacuum ghost. The Rarita line carries \(A=\{0,2,8,4,5\}\), the mixed line \(B=\{1,6,9,3,7\}\); the braces name the partition. Both run from the action junction at their right ends to the SUSY junction at their left, with \(p_R-p_L=h\) at each step. The signs, full nonlinear connection and flux tensor, and the choice of a \(+p_R\) form derivative at the action junction are specified in Memo 13. The universal separation weight, overall units of the action and BV bracket, Wick/statistics factors of the parent sum, and the charged-volume/neutral detector coefficients are separate.

The open Rarita table is the first derivative of six signed free numerators and five Pauli insertions, on all 352 covariant input sources. The mixed table propagates through every coupled metric/three-form vertex and the complete \(H\psi\psi\) or \(C\psi\psi\) conversion to the external charged spinor. Include both the slope times the tangent right four-form mark and the strict value times its normal mark. A right three-form source of boost weight less than zero gives neither term: the mixed line has \(b_L+b_R=4+s\) at normal order \(s\), and the left Rarita source has \(b_L\le4\). The simplex polynomials have degrees at most five for the Rarita derivative and six for the marked mixed derivative, integrated exactly with the 28- and 84-node rules. A fixed-order implementation with rational operations at each node and an independently accumulated integer-moment implementation agree.

| Orders on the two lines | Hatted connection | Hatted flux | Sum |
|---|---:|---:|---:|
| 02845 and 16937, at simplex nodes \((1,2,3,4,5,6)/21\) and \((2,1,4,3,6,5)/21\) | \(1090044816341/64336683773061\) | \(-134332560350935/450356786411427\) | \(-126702246636548/450356786411427\) |
| Same two orders, integrated | \(2791797887/125709179904000\) | \(-23446360891/879964259328000\) | \(-1951887841/439982129664000\) |
| All orders, integrated | \(65396372758873/1319946388992000\) | \(8787647732981/188563769856000\) | \(2115165114829/21999106483200\) |

In the full sum the Rarita and marked tables have 16,030 and 4,875 nonzero entries, respectively. For the single integrated order the two counts are 2,966 and 3,487. The nonlinear source combines indices before any physical projection at the junction. The physical-screen formulas of Memo 19 independently verify a regular part of both full tables, including zero coordinates. For example the marked mixed entry \((177,464)\) is \(-67/2835\), where the right mark is \(e_4f_1f_2f_3\). Its phase integral inserts the extra \(k_R\) into the unmarked source \(e_1e_2e_3\). On the Rarita table the \((183,34)\) entry is \(323/725760\). Four source columns tested by this method contain 51 nonzero entries on the selected free left rows.

## Both charged orientations from one calculation

Let \(S=(4,2,2,3)\) in the four-dimensional upper screen and set \(g=N(S)B_{-1}\). This proper complex Lorentz transformation acts on the original upper five-space by the identity on its first four coordinates and by \(e_4\mapsto-e_4-S\); it swaps the two charged momenta, fixes the eight neutral momenta and the normal direction, and sends every neutral potential to its negative. Write \(g_s\) for the rational spin lift used in Memo 20. Its bilinear is \(-1\) times the original, and it sends the rigid top to its negative. The true Spin lift can be taken to be \(i g_s\).

For every trace axis the orientation-one three-form differs from \(-256gC_0\) by a free form gauge only. The difference is zero on axis zero and has three potential coordinates on the other axes; its field strength is exactly zero on all four. The orientation-one gravitino is *exactly* \(-g_s\psi_0\) in the released representatives. Every neutral form in an ordinary Hessian, including the integrated Chern–Simons Hessian, and the upper form at its ordinary vertex enter through field strength. For these central-ghost terms counted with all matter on the ordinary paths, Lorentz covariance therefore gives the multiplier \(+256\) for the reversed charged orientation at the corresponding relabelled split. The eight neutral minus signs multiply to one. The upper form contributes \(-256\), and the transformations of the two spinors (the ghost and the external gravitino) give the other minus sign. The pointwise reversed Pauli calculation reproduces this multiplier separately on both source terms. In the released upper functional the two orientation factors are \(1/[8(-1/16)]=-2\) and \(-1/(8\cdot16)=-1/128\), before the common neutral covector weight. The two matched orientation contributions are equal after these factors. For this paired contribution their combined weight is \(-4\) times the orientation-zero table value in the present spinor/field units. A conversion to the original spinor bilinear and the remaining common graph units is still required.

## Polarization weights

There are three independent neutral directions in \(D/\langle h_i\rangle\) per slot. Before any quantum computation the 231 signed integer fixture weights give one eight-index tensor with \(3^8=6,561\) coordinates, all nonzero. Over the rational numbers all 70 four-against-four flattenings have rank 81, certified modulo 1013. For a Bose-symmetric sum one can also symmetrize the two identical momentum pairs, independently. The resulting flattenings have ranks 36 on two partitions, 54 on 44, and 81 on 24. The two exact modular tests saturate the evident dimensions after symmetrizing identical slots on the same side. Thus the raw neutral weights alone do not have a lower product rank across these partitions. The Clifford transfer imposes further restrictions on the diagrams that these weights actually test.

## Replays

Run Python with bytecode generation disabled. hard_pauli.py --integrate reproduces the single integrated order. hard_pauli_labelled.py --full --save builds/resumes the two specified tables, and replays their contraction if complete. hard_table_check.py checks selected complete columns against the separate physical method. In the stored JSON, components are \((\text{left index},\text{right index},\text{exact rational})\). hard_charge_exchange.py tests both-spinor and both-form transformations. hard_covector.py contracts the released neutral weights and certifies the ranks; it depends only on NumPy in addition to the existing arithmetic.

- hard_pauli.py — 353273c7b8c3469af1155414c693cee0c86f7626e8f252ff8a8d0aa666e04a7a3
- hard_pauli_labelled.py — cd9bc5c84fe9307e258e2a4d47b48fb2df83a7e463d54019410860cf96f5304f
- hard-first-rarita.json — 6bb82dc6acc19dc5fa7b0dbe68754aa0eeba8a530fcc9b4c4c5e4b633ec6d9a7
- hard-first-marked.json — 329f31d8b6a835c722dd14d335c8289216332b33c4b711e558840dec6db34eef
- hard_table_check.py — 48ac0361d3193d00dbafe9a8ad21fdf39e2482587c91f3387705b41e8371f0d1
- hard_charge_exchange.py — ee923849a577edee7d30a163411ec08a0208301a2ab944342bbd5b6706fbcfa0
- hard_covector.py — 39c96ea0d9674fa0c798feed5d7359dcae42f96bca555da4c8ad95b05d4afc4b

The earlier two-bottom allocation of Memo 13 exhausted its field species after the pure-bottom endpoint selection. The released upper used here has charged waves outside that sector, and additional action/transformation vertices are allowed.

