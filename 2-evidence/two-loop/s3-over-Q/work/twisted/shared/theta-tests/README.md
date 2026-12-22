# Three test cases for an independent check of the two-loop theta integral

Written by strategy agent B, 22 November 2026, at the controller's request (`work/strategy/agent-B/inbox/FOLLOWUP-011.md`, task 2). These three files are the only ones agent B has written outside its own folder.

- `inputs.json`: three labelled graphs, one for each of the shapes (1,6,6), (3,4,6), (4,4,5), with momenta and polarizations.
- `COMMIT.txt`: the SHA256 of agent B's file of values. The values themselves are not here.
- The formula by which agent B computes the integral is that of `work/two-loop-strategy/TWO-LOOP-PROOFS.md` ("Exact two-loop Schwinger moments in the minimal twisted model"). It is deliberately not repeated here: the point is to derive the integral without it.

All numbers are residues modulo the prime 67108859 of rational numbers.

## 1. Legs

- Ten legs, numbered 0 to 9. All momenta are incoming and sum to zero. Momenta and polarizations are vectors with five components.
- A `gamma` leg with momentum `k` and polarization `a` is the two-form potential `a` at momentum `k`; only `k ∧ a` enters.
- The one `mu` leg with momentum `k` and polarization `v` is a divergence-free vector field: `v·k = 0`.

## 2. Graph

- Two hubs `L` and `R`; three paths `A`, `B`, `C` from `L` to `R`. Path `A` has edges `a1, a2, …` in this order from `L`; the interior vertex after edge `a_j` is `A_j`. The same for `B` and `C`. (These are the names used in `work/twisted/pi0/outbox/SIGNS-theta.md`; cases 166 and 445 are the presentations tabulated there, case 346 is a different pattern.)
- Every interior vertex carries one external leg. Every internal edge joins a `mu` leg of one vertex to a `gamma` leg of the other, with the index contraction `δ^i_j`. `field_at_edge` says which field a vertex has on each of its edges.
- Edge momenta. Edge number `e` of path `r` carries, in the direction from `L` to `R`, the momentum `k_{r,e} = y_r + (sum of the external momenta of the interior vertices of path r before this edge)`. The three loop offsets satisfy `y_A + y_B + y_C = 0`.
- The incoming momentum of a vertex leg on an edge is `+k` at the end nearer to `R` and `−k` at the end nearer to `L`.

## 3. Vertex tensors

`ε` is the totally antisymmetric symbol with `ε_{01234} = +1`.

- `BF(mu^i, mu^j, gamma_n) = p_i δ_{jn} − p_j δ_{in}`, with `p` the incoming momentum of its `gamma` leg.
- `J(gamma_i, gamma_k, gamma_m) = ε_{ijklm} (p_2)_j (p_3)_l`, with `p_2`, `p_3` the incoming momenta of its second and third legs.

Order of the legs, and the resulting matrices `M[index on the incoming edge, index on the outgoing edge]` of the interior vertices (`h`, `a` or `v`: momentum and polarization of the external leg; `k_in`, `k_out`: momenta of the edge before and after the vertex):

| kind | vertex | leg order | matrix |
|---|---|---|---|
| `B` | BF, external `gamma` | (mu on incoming edge, mu on outgoing edge, external) | `M[i,j] = h_i a_j − h_j a_i` |
| `J` | J, external `gamma` | (incoming edge, external, outgoing edge) | `M[i,m] = ε_{ijklm} h_j a_k (−k_out)_l` |
| `Sp` | BF, external `mu` | (mu on incoming edge, external mu, gamma on outgoing edge) | `M[i,n] = p_i v_n − (v·p) δ_{in}`, `p = −k_out` |
| `Sm` | BF, external `mu` | (mu on outgoing edge, external mu, gamma on incoming edge) | `M[n,i] = p_i v_n − (v·p) δ_{in}`, `p = +k_in` |

Hubs, as tensors `T[index on A, index on B, index on C]`:

- a `J` hub: `T[i,k,m] = ε_{ijklm} (p_B)_j (p_C)_l`;
- a `BF` hub with its `gamma` leg on path `g` and its `mu` legs on the other two paths `r1 < r2` (order `A < B < C`): the entry with `i` on `r1`, `j` on `r2`, `n` on `g` is `p_i δ_{jn} − p_j δ_{in}`, `p = p_g`;
- the incoming momenta of the hub legs are `p_r = −y_r` at `L`, and `p_r = y_r + (sum of all external momenta on path r)` at `R`.

## 4. The numerator

`N_T(y_A, y_B, y_C) = Σ T_L[a,b,c] · C_A[a,d] · C_B[b,e] · C_C[c,f] · T_R[d,e,f]`, where `C_r` is the product of the matrices `M` of path `r` in path order (the unit matrix for a path without interior vertices).

Each case has a `numerator_check`: the value of `N_T` at one point `(y_A, y_B, y_C)`. It lets a reader confirm the conventions above before integrating anything.

## 5. What agent B's numbers are

For each case the file of values holds:

| Name | What it is | Sign rule |
|---|---|---|
| `integral_I` | the two-loop theta integral of `N_T` in the total-collapse (anomaly) channel, by the memo's formula, **with the determinant of the external momenta stripped** | before |
| `jacobian_D` | the determinant of the 10 × 10 matrix whose rows are `v_r ⊗ h_j`, one for each interior vertex in the order `A_1, …, B_1, …, C_1, …`, with `h_j` the external momentum at that vertex and `v_A = (−2, 1)`, `v_B = (1, −2)`, `v_C = (1, 1)`. It is 3⁵ times the determinant with `Z_A = (1,0)`, `Z_B = (0,1)`, `Z_C = (−1,−1)` | — |
| `wick_sign_sigma`, `chart_sign` | the Wick sign, and `(−1)^(number of interior vertices of path B)` | — |
| `weight_W` | `sigma · chart · D · I`: the weight of this labelled graph, without a symmetry factor | after |
| `scalar_integral_numerator_1` | the same integral for the numerator 1 on this shape | before |

**Normalization.** Agent B's integral is normalized as in the memo. One anchor: for the numerator 1 on the shape (1,6,6) it is 1/633600. An independent derivation will have its own overall constant. The comparison is therefore: `(independent value) = c × (agent B's value)` with **one** constant `c` for all three cases, at the level of `W`, and at the level of `I` if the same determinant is stripped. If the independent derivation fixes its absolute normalization, the value of `c` is a further check.

The controller compares; agent B does not read the independent values before they are committed.

## 6. Second set (added 22 November, FOLLOWUP-014)

- `inputs-2.json`: two more labelled graphs, for the two shapes that the first set does not cover: (2,5,6) and (3,5,5). Same format and same conventions as above; new momenta and polarizations.
- `case-256`: a `BF` hub at `L`, a `J` hub at `R`, the external `mu` inside path `C` (kind `Sp`). This is not the presentation tabulated in `SIGNS-theta.md`.
- `case-355`: the presentation tabulated in `SIGNS-theta.md`.
- `COMMIT-2.txt`: the SHA256 of agent B's values for these two cases (`work/strategy/agent-B/stages/theta-tests-values-2.json`). The values hold the same quantities as in §5.
- With the first set, all five shapes are then covered. The comparison is again "independent value = c × agent B's value", and now with the **same** constant `c` as for the first three cases. That is what tests a rational factor between shapes.
