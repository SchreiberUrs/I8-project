# Memo 13. A nonzero integrated CJS junction with two actual open currents

20 November 2026. For a fixed partition of ten on-shell waves, the Pauli action cubic coupled through the canonical gravitino edge to the quadratic-gravitino SUSY transformation gives a nonzero rational number **after integrating both open currents and summing the 120 orderings on each line**. For the ghost \(e_0\wedge e_1\) the result is \(28909/76204800\) in the stripped orientation specified below. The computation uses the complete gauge-fixed field indices of these two currents. This is a value for one junction, with one fixed allocation of the external waves. Other source vertices, placements of the external ghost, partitions, tree restorations and the calibrated quotient are still open. In particular this number gives neither the sign nor the magnitude of \(f(A_2)\).

## External data

Line A has the five cyclic bottom three-forms of Memo 11, \(h_i=e_i,\ A_i=\bigwedge_{j\notin\{i,i+1\bmod5\}}f_j\) in increasing original order. Line B starts from the same fixture with label 4 replaced by \(f_2\otimes e_4\), as in MIXED-BOTTOM-WARD.md. Reverse its five momenta. Apply the cyclic permutation \(i\mapsto i+1\bmod5\) of both \(e_i,f_i\), then apply the upper null rotation
\[
 e_i\mapsto e_i,\qquad f_i\mapsto f_i+\sum_jB_{ji}e_j,\qquad n\mapsto n,\qquad
 S_B=\exp\!\big(\tfrac12\sum_{i<j} B_{ij}\gamma(e_i)\gamma(e_j)\big)
\]
on its spinor. The nonzero upper entries \(B_{01},B_{03},B_{12},B_{24},B_{34}\) are \(1,-1,2,1,1\). The waves conserve the total eleven-momentum and are individually physical. The fixed allocation matters: the two sets are rotated relative to each other. These are complex polynomial data at a null specialization of the local coefficient. No scattering integral at an unresolved massless threshold is used.

Use the field/kinetic normalizations of MIXED-BOTTOM-WARD.md with the form orientation tied to the Clifford volume. The Rarita path has a leading unit \(D(p_R)\), then five steps \(-D(p_L)U(F)/4\). The mixed path has four external form waves and one external gravitino; its three-form input evolves through all three allowed bosonic cubic transitions until its mixed vertex, then through the Rarita steps. Include the \(H\psi\psi\) mixed vertex as well as the \(C\psi\psi\) one when needed. At the ordinary junction attach the form derivative \(+p_R\) as the stated marking convention. The marked tensor on line B acquires net positive sign when all five momenta are reversed: the odd coefficient changes sign, and so does the form derivative; equivalently the full marked polynomial has seven momentum factors counting the internal derivatives and propagator numerators, before selecting one normal. The four background flux signs multiply to \(+1\). The hatted-connection and hatted-flux derivatives are divided by their common \(i\). The central Pauli tensor is the unit \(U\) of Memo 11. Use the Majorana pairing normalized by \(\langle1,e_0e_1e_2e_3e_4\rangle=1\). Overall effective-action factors, the normal jump constants, canonical/Wick multiplicity and the universal slope weight are not included in the displayed numbers.

## The two tables

For each ordering let \(a_R=Q_5-\sum u_j Q_j\) and take the other tangent means \(a_j\) as in Memo 4. The two simplex integrations are independent. On the strict configuration the six-propagator odd read is exactly first order in \(q\) in the corresponding numerator at \(a_j+qn\); no tangent Gaussian pair occurs. In the marked current retain both \(a_R\wedge C\) times the odd term and \(n\wedge C\) times the even term. One may equally set the right source to \(\iota_{p_R}J_4\) before extraction. This latter prescription is a separate check for the entire labelled entry below.

The numerical tables contain the full unprojected coefficient, including every vector, spinor, metric and form index supported in this sector in the stated gauge. The longitudinal boost restricts the pure right vector-spinor input to weight at least \(3/2\). For the mixed line with a three-form input, the minimum input weight is 2 for the first normal term and 1 for the even term that can multiply the normal derivative. At integer means scale every derivative and free slash, including the derivative on the external gravitino, by the common barycentric denominator. The ordinary and marked numerators left after the normal extraction are polynomials of degree at most five and six in the simplex variables, respectively. The 28-node rule and an 84-node degree-seven simplex rule integrate them exactly. The latter checks every permutation orbit of monomials of degree seven. An independent degree-six integer-grid evaluation with a four-form source inserted before the propagators gives \(257/90720\) on the marked table coordinate (289,225).

There are 500 nonzero entries in the integrated labelled Rarita table and 814 in the marked mixed table. For order 01234 on each line alone the counts are 100 and 200. At the rational interior point of Memo 11 the full unprojected first-normal Rarita matrix equals its explicitly projected rank-one matrix on all 352 possible right basis sources. The same check on all 165 right three-form sources gives rank one for the unmarked mixed derivative and zero for its entire order-zero matrix in this order. The final computation does not presume this equality in other orderings or impose a physical projector on the stored tables.

## Contracting the nonlinear SUSY source

For factorized left vector-spinors \(u\otimes s,\ v\otimes t\), use the coefficient of two ordered odd parameters. Write \(P=u\wedge v,\ L_a=\langle s,\gamma_a t\rangle,\ D_{ab}=\langle s,\gamma_{ab}t\rangle\). For an output vector tester \(c\) the quadratic hatted spin connection and flux reduce to
\[
 \hat\omega_c/i=\tfrac18\{L(c)P+L\wedge\iota_cP\},\qquad
 \hat F/i=\tfrac14 P\wedge D .
\]
Here \(\hat\omega_c\) denotes the two-form with components \(\hat\omega_{c ab}\). The five-gamma torsion contributions cancel the explicit five-gamma term in the hatted connection. Substitution in the ordinary CJS supersymmetry transformation gives
\[
 \frac{R^\psi_{,\psi\psi}(u s,v t;\xi)_c}{i}
 =\frac1{16}\gamma(L(c)P+L\wedge\iota_cP)\xi
   +\frac1{48}\{\gamma(c)\gamma(P\wedge D)-3\gamma(\iota_c(P\wedge D))\}\xi .
\]
This uses the complete quadratic transformation of these two fermion slots. A separate component replay uses the unsimplified contorsion, explicit five-gamma addition and all 24 permutations of the supercovariant flux. It also compares the transpose used to apply the Pauli tensor with its direct matrix on every possible input, including the normal direction. The classical formulas are [Michishita, arXiv:1606.08171, eqs. 2.1–2.6](https://arxiv.org/html/1606.08171v2).

For a left output of each integrated table, feed the two corresponding basis vector-spinors into this formula. Use the marked line's right four-form as \(F\) in \(U(F)\), act on the resulting vector-spinor, and read against the Rarita table's right row. Sum over both complete left indices. This directly implements the oriented contraction \(S_{\bar\psi\psi C}\,R^\psi_{,\psi\psi}\) for these assignments; the two odd source fluctuations have been antisymmetrized as above.

| Ghost \(\xi\) | Connection contribution | Flux contribution | Sum |
|---|---:|---:|---:|
| \(1\) | \(-31051/559872000\) | \(31051/559872000\) | \(0\) |
| \(e_0e_1\) | \(3831187/27433728000\) | \(6576053/27433728000\) | \(28909/76204800\) |
| \(e_0e_2\) | \(-1248347/3048192000\) | \(295567/3048192000\) | \(-47639/152409600\) |
| \(e_0e_1e_2e_3\) | \(8146213/13716864000\) | \(-5185213/13716864000\) | \(47/217728\) |

As an ordering control, restricting each line to 01234 gives \(0,-1/228614400,1/293932800,379/27433728000\) in the same ghost order. For the two-form ghosts the labelled sum even has the opposite sign to that individual ordering. The vacuum-ghost zero above is a cancellation within this junction on this fixture.

## Replays and scope

- integrated_source_lines.py, SHA-256 4dc9c7254a86ff0afbbe878213cb636e8d479ccaae5069db0caebca97dbb2cf0, generates the tables with --save for a single ordering and --all --save for all internal orderings.
- ordered-rarita.json and ordered-marked.json have SHA-256 18f8d18cadfb0dee41574854d8df96f5fe7fe17eefce9c9a39fa4e890e43bff2 and d352baf9416001101fb3230348cf4ac919647ee94e20a094ad4c3455fc87d06b. labelled-rarita.json and labelled-marked.json have SHA-256 bd1274709d1fe16a57bcf5cb6e00ace1bd0673016bbb2a33f63dbe49444f9a58 and 2cda6a8f948e20dfca12b7157d139808756fc59b6b1df4eef69d715f9d204bf9.
- physical_factors.py (aa5ee866d9eb81e42bcced5fa3df15981490cf5440ebe34b024155a189d04b9e) and central_torsion.py (51d7f7c79cb1edaa13198c4372910cd55913d45d4904333a50bd83431419ad71) reproduce the coherent-state check at one interior point.
- integrated_torsion.py (6bca2a7f9cf04f41951cd936cb05d1b9d1811a3bbde8e36dd444c72b2e8883be) executes the contraction; pass --all for the table above. source_contraction_check.py (ee3e451000efa4b8553e5d1df00590c253e718fd0edc861f09d5c55a188e4408) verifies the input hashes, the independent source identities and the marked integral. Use Python with bytecode caching disabled.

The result closes a narrower possible explanation for vanishing: the physical flux and gravitino currents do not automatically kill the full quadratic-fermion SUSY source at the Pauli junction. A common change of field coordinates or gauge may redistribute this value among source or contact terms. No comparison with \(b^3\) is appropriate until the whole matched representative has been evaluated on a boundary-killing row.
