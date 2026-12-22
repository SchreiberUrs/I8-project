# The compensating quartic on the Memo 5 fixture

A direct evaluation of the differentiated CJS quartic action restores the free Ward sum for all four chosen waves. For each of the two assignments of the three-forms, and separately in both gamma ranks, the balance is as follows. The units and spinor orientation are those of Memo 5.

| Coefficient | Cubic Pauli action applied to \(R^\psi_{,eC}\) | Frame variation of the Pauli action applied to \(R^\psi_{,C}\) | Sum |
|---|---:|---:|---:|
| Pure diffeomorphism frame, rank six | 24 | −24 | 0 |
| Pure diffeomorphism frame, rank two | 24 | −24 | 0 |
| Symmetric frame, rank six | 12 | −12 | 0 |
| Symmetric frame, rank two | 12 | −12 | 0 |

In the quartic action convert both gravitino covectors and all four form indices to the local frame. For \(\delta e=p\otimes X\) each covector varies by \(u\mapsto-p(u\cdot X)\), and the determinant variation vanishes. In this example the variation of the form slots alone gives the entry in the middle column. Varying the slot of the linearly transformed gravitino gives zero in the chosen spinor entry, as does varying the external gravitino's coframe. Reversing the shear gives the second half of the symmetric-frame check. This calculates the middle column independently of the classical Ward equation.

The free variation of the coframe and the potential on the external gravitino vanishes for all components: its row annihilates \(\gamma^a\xi\) and \(\gamma^{ab}\xi\). The action has no elementary \(\psi^2 C^2\) vertex. The possible cubic Chern–Simons term has \(F_1\wedge F_2=0\). The free Euler terms vanish on the external data, and the constant spinor has zero inhomogeneous variation. These observations account for the other terms in the on-shell four-wave, rigid supersymmetry Noether identity in the coordinate coframe chart. The symmetric-frame table evaluates the same first-order terms for the indicated symmetric perturbation.

Thus the ordinary classical Ward identity is respected. Its zero leaves two definite, opposite nonzero contact terms. The oriented normal loop prescription assigns the two graph topologies different weights. One cannot infer that their weighted local sum is zero from the unweighted classical identity.

Replay with Python and bytecode caching disabled using quartic_ward.py. SHA-256 is e000634c493b69917663d63891deb42f3464df37f36b4670c297586b52c2d3a3. It verifies the hash of source_permutations.py, whose dependency chain and conventions are recorded in Memo 5. The action and SUSY variations are from Michishita, [arXiv:1606.08171](https://arxiv.org/html/1606.08171v2).
