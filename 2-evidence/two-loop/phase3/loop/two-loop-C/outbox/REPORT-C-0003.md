# REPORT-C-0003: smoothing weight count (S2′), exact external representatives (S1a), and the start of the CK loop closure (S1′ i–ii)

Track C, Claude worker, 20 Nov 2026, 09:02Z–11:10Z. Instruction: `inbox/INSTR-C-0003.md`. Interim notes:
- NOTE-C-0003-1: plan.
- NOTE-C-0003-2: C3.1.
- NOTE-C-0003-3: C3.2.
- NOTE-C-0003-4: C3.3, interim.

Labels:
- **Proved:** an exact certificate (exact rationals), or a complete argument under the stated premises.
- **Verified:** exact arithmetic in Z/P at random points. P is two 24-bit primes, or two 20-bit primes where marked. A false zero then needs an accident of probability about deg/P per point.
- Otherwise **conditional** or **heuristic**.

**Sampler correction.** The interim notes NOTE-3 and NOTE-4 used random pure spinors made only from Spin(10) unipotents. Those lie on a hypersurface of the 23-dim cone (tangent rank 22). I found this at 10:35Z. The sampler now includes Spin(11) factors 1 + c w_i G¹⁰ (tangent rank 23, recorded in the JSON), and every result below was re-run with it. **All interim results are reproduced unchanged.**

**Sources.**
- Ben-Shahar–Guillen arXiv:2305.19898v1 (placed by Urs; 29 pp, SHA-256 0c6666d2…687234) was used for the recursion and for checks.
- Cederwall 1001.0112, Karlsson 1412.5983 and Cederwall–Karlsson 1212.5175 were consulted through the web reader. It would not return eq. 4.4a of 1412.5983 verbatim.
- The deliverables contain only equation numbers and short formula fragments.

## Verdicts (first)

**C3.1 (S2′): both smoothings are β+ρ-neutral, so the C2.1 conclusion holds for both.**
- *Proved* (exact bookkeeping, `C0003_smoothing.py`): the weight count.
- *Conditional:* with CK's η-smoothing (1212.5175 eq. 3.7), the radially critical term moves to the joint apex. This assumes the f-sector measure is the nonminimal copy (saturation f⁷g⁹).
- *Heuristic:* the ε→0 coefficient is −∫J(Ω).
- Content of the count:
  - Requiring Q to stay of type (1,1) fixes the f-sector weights: f ~ λ, g ~ θ, f̄ ~ λ̄, ḡ ~ r.
  - The generators gW + f̄V̄ and all terms of {Q,·} (f∂_λ, gD, ḡ∂_r, f̄∂_λ̄) are of type (0,0). So the smoothing commutes with Q and with the extended S'', and at finite ε the Ward identity reduces to Stokes in the enlarged variables.
  - The Gaussian {Q, f̄g} is of type (2,0), like X.
  - The f-sector measure plus saturation shifts the apex exponent by 16 + 16 − 39 + 7 = **0**, in every round.
  - A's tangent shifts are degree-0 OGr(2,11) chart translations of type (0,0). This is conditional on their being purely angular, as A implements them.
- **Nothing in the decision changes.** Admissibility is still the vanishing or locality of a Cartan residue. Under the f-smoothing it sits on the joint Cartan locus.

**C3.2 (S1a): done.** Exact θ-expanded pure-spinor representatives now exist, with closure and injectivity certified, for:
- A's 128 gravitino states on **all five cut lines**;
- the five flux externals;
- the λ² gauge parameter, as an exact finite formula.

Scripts: `C0003_superfields.py`, `C0003_externals.py`, `C0003_highorder.py`.
1. *(proved)* **Convention dictionary** to A's frame:
   - their C_{αβ} = C and C^{αβ} = −C; (γ^a)_{αβ} = CG^a and (γ^a)^{αβ} = G^aC;
   - their η = −S, forced by their Clifford relation;
   - a k-form with both spinor indices down is s_k CG^{(k)}, with s_k = (−1)^{⌊(k−1)/2⌋}; with _α^β indices it is s_k CG^{(k)}C;
   - spinor products follow their A.18;
   - Q = λ^α(∂_α − ½(γ^aθ)_α k_a). The other sign fails closure at θ⁵.
2. *(proved, exact rationals)* The slot engine reproduces the printed expansions identically: (4.30) for graviton and 3-form, (4.31) for the gravitino on an A screen state, and the ε-terms of (4.32).
3. *(verified)* **Reading of (3.22)/(3.24).**
   - T = (1/36)[δγ⁽³⁾ + (1/8)γ⁽⁵⁾];
   - R = (1/6)[δδγ⁽²⁾ + (1/24)γ⁽⁶⁾].

   A 4-parameter fit of 3-form closure at θ⁵ has rank 4 and the unique solution (1,1,1,1) in this reading.
4. **Q-closure, Q₀U_{n+1} + Q₁U_{n−1} = 0.**
   - *Proved, exact over Q:* through θ⁵ for graviton and 3-form; through θ⁶ for the gravitino.
   - *Verified, two primes:* through θ¹² for graviton, 3-form and random combinations of the 128 line-1 states.
   - *Verified, two primes:* through θ⁸ on every cut line and for every flux external.
   - *Verified:* through **θ¹⁶** for a line-1 gravitino combination.
5. *(verified)* **Map to A's states.** On each line j = 0..4 the screen states are γ-traceless, Dirac and transverse (exact). ψ ↦ U₄ has **rank 128**, from 150 random (λ, θ) samples. Injectivity into cohomology is *conditional* on the standard identification of ghost-3 cohomology with on-shell fields modulo gauge.
6. *(proved)* **λ² gauge parameter.** For pure-gauge c = p_[a s_bc] one has H = 0, so the recursion stops and U = U₃ = −⅛Y³c exactly. Moreover U = QΛ_s with **Λ_s = ¼(λγ^bθ)(λγ^cθ)s_bc e^{ip·x}**, and Q₀Λ_s = 0 by purity. This was checked exactly for all five external momenta.
7. *Route.* I used the paper's recursion rather than the preferred ansatz route, which C2.2 showed cannot be solved pointwise. Exact closure certifies the recursion.

**C3.3 (S1′ i–ii): (b) partial.**
- Step i is done.
- Step ii has started with four exact pieces: the Berezin reduction, R^a, b₀ and b₁.
- b₂ is open: half of its identity is solved and half is not.
- No defect number yet.
1. *(proved; toy-verified)* **Berezin reduction** (`C0003_saturation.py`): ∫d²³r d³²θ e^{−rθ} r^J F = (−1)^{MN} det(B)⁻¹ σ(m) f(u_J, w₁..w₉), checked against a brute-force Grassmann algebra for all m.
   - In 11D (exact): R_λ̄ = {r : λ̄γ^a r = 0} has dimension 23, and its annihilator W = span{G^aλ̄} has dimension 9.
   - For D^I under CK's regulator k((λD)S + (λγ_abD)S^ab): the paired directions span{λ, G^{ab}λ} are exactly the cone tangent space (dimension 23). So only a D^I 9-form survives, evaluated on the 9 covectors CG^aλ.
   - Consequence: the 2³²-dim θ-expansion is never needed. Each external is needed only to about θ¹⁴, on explicit vectors, which is what the slot engine computes.
   - Selection rule: the tree corner ⟨B (R₀U)(R₀U)U⟩ on (flux, ψ, ψ) vanishes (θ-budget 9 < 11). R₀R₁ is the first nonzero term.
2. *(verified, two primes)* **CK operator R^a** (`C0003_Roperator.py`). I imposed Cederwall's defining relation (λγ_abλ)[Q,R^b] = 0, with Q = λD + r∂_λ̄, order by order in r.
   - r¹ fixes R₀:R₁. Its magnitude equals Cederwall's 1 and Karlsson's unit-weight L⁽¹⁾, once {D,D} = −2γ∂.
   - r² and r³ force Karlsson's relative coefficient **−2/3** between his two N-structures (4.4b).
   - The full system has the one-dimensional solution (1, −1, 4/3, −8/9), in my unit tensors.
   - Cederwall's form {s, η⁻²(λ̄γλ̄)(λ̄γr)}(λγw) cancels R₁ identically.
3. *(proved, exact)* **b₀:** {λD, b₀} = −½□ with BSG's D, i.e. ∓□ with {D,D} = −2γ∂. The ordering γ^iγ^{ab}λ is forced, since the other ordering is not proportional to k².
4. *(verified, two primes)* **b₁ from {Q,b} = □ at order r¹** (`C0003_bghost.py`): {q, b₁} + {s, b₀} = 0 is solved exactly, and the solution is unique modulo identically vanishing structures. With L₁ = MP − PM:
   - b₁ = −η⁻²L₁(λγ^aD)(λγ^{bcd}D) − η⁻²L₁(λγ^{abc}{}_{ij}λ)N^{di}∂^j − ⅓η⁻²L₁(λγ^{abc}{}_{ij}λ)N^{ij}∂^d + ⅔η⁻²(MP)_{ad}(λγ^{ad}{}_{ijk}λ)N^{ij}∂^k;
   - this is relative to b₀ = ½η⁻¹(λ̄γ_abλ̄)(λγ^{ab}γ^iD)∂_i;
   - it is Karlsson's b₁ₐ and b₁b structure, with his N normalized as ½ of mine, plus the "trace part".
5. *(exploratory)* **b₂** (`C0003_bghost_r2.py`). I ran a complete covariant ansatz: all 52 + 7 r¹ and 787 r² contraction patterns, solved jointly at 4 generic points mod a 20-bit prime.
   - The antisymmetric two-D part and the scalar part of the r² identity are solved by three D·N structures (coefficients −8, 4, 2/3). This verifies at new generic points.
   - The N-part fails at most new points.
   - So b₂ is **not** found in the N^{ij} (tangent) span. The likely missing class is the gauge-covariant combinations of non-tangent (λγ^{(3)}w) derivatives, as in Cederwall's R₂ form. Reading 4.4a verbatim will settle it.

   I verified the found solution at six new generic points (`C0003-bghost-r2.json`). The two-D antisymmetric part and the scalar part vanish at 6 of 6. The N-part vanishes at only 1 of 6.

## Updated estimate for S1′ (realistic)
- **ii, remainder (≈ 1 day):**
  - b₂, b₃ and T, verified by {Q,b} = □ and (λγ_abλ)[R^a,R^b] = (3/2){Q,T} with the methods of `C0003_Roperator.py` and `C0003_bghost.py`: ≈ 0.3 day once 4.4a is readable.
  - The cut integrand at fixed (λ, λ̄): bδ on the five cut lines, five vertices B R R, regulators, θ/r and D^I saturation through the reduction lemma: ≈ 0.7 day.
- **iii (≈ 1–1.5 days):** restrict to A's Cartan normal lines λ(t) = e₀ + t v. Get the exact Laurent coefficients (pole ≤ 25) by evaluating at many t mod p and interpolating. Then the angular moments (A0016), the E₀ residue −∫J(Ω), and the E_c apex term.
- **iv (≈ 0.5 day):** assembly on the rank-one cycle 0,61,9,0,4,0, with `C0001_line_complex.py` as the control, for all five gauge-parameter placements.
- **Total ≈ 2.5–3 researcher-days**, down from 4–6. S1a, R^a, b₀ and b₁ are done, and the reduction lemma removes the θ-expansion obstacle.
- CPU per point: seconds to minutes. The engine costs 2^n per field; θ¹⁶ takes 2 min at batch size 1.

## Next instruction I would give myself (INSTR-C-0004 draft)
> **Prerequisite:** Urs places PDFs of Karlsson 1412.5983, Cederwall–Karlsson 1212.5175 and Cederwall 1001.0112 for reading (as for 2305.19898). b₂, b₃ and the loop measure must be transcribed verbatim.
> **C4.1 (b and T).** Transcribe b₂, b₃ (eq. 4.4a, with footnote 19's signs) and T (4.4c). Verify, order by order in r: {Q,b} = □ (extending `C0003_bghost.py` to r², r³, r⁴), bψ_on-shell = 0, and (λγ_abλ)[R^a,R^b] = (3/2){Q,T}. Fix normalizations against b₀, b₁ and R from C0003.
> **C4.2 (cut integrand).** On the rank-one cycle, build the one-loop maximal-cut CK integrand for the Ward word: four flux U's, one QΛ_s, five cut lines with bδ/p² residues, regulators e^{{Q,χ}} e^{−X}, and loop variables p^I, D^I, N^I, N̄^I, S^I. Evaluate it pointwise at exact (λ, λ̄) through the reduction lemma: θ on {G^aλ̄}, D^I on {CG^aλ}. Control: replacing the cut kernels by the physical projection must reproduce `C0001_line_complex.py` (403701760 up to normalization).
> **C4.3 (Cartan residue).** On A's normal lines, extract the t-Laurent coefficients exactly, then −∫J(Ω) and Tr_rel J(Ω). Report one exact number per gauge-parameter placement, or a proof that it vanishes.

## Reproduction and hashes
All commands run from `two-loop-C/work/`. The scripts import track A modules read-only from `../../two-loop-A/work`. They ran in my cloud sandbox, one process at a time: Python 3.13, numpy 2.5.3, python-flint 0.9.0, sympy. Set `CPRIME=1` for the second prime (`C0003_Roperator.py`, `C0003_bghost.py`).

| command | output | runtime |
|---|---|---|
| `python C0003_smoothing.py` | `C0003-smoothing.json` | < 1 s; replayed byte-identically on the shared VM (SHA-256 42479484…af56182) |
| `python C0003_superfields.py` | `C0003-superfields.json` | 294 s |
| `python C0003_externals.py` | `C0003-externals.json` | 241 s |
| `python C0003_highorder.py 15 0` | `C0003-highorder.json` | 125 s; an earlier run with prime 1, before the sampler correction, gave the same result |
| `python C0003_saturation.py` | `C0003-saturation.json` | 1 s (deterministic; hash reproduced) |
| `python C0003_Roperator.py` | `C0003-Roperator.json` | 26 s |
| `python C0003_bghost.py` | `C0003-bghost.json` | 2 s |
| `python C0003_bghost_r2.py` | `C0003-bghost-r2.json` | about 10 min |

The manifest `work/C0003-manifest.json` has SHA-256 1f59c25fdd94392acd8832bb9f3bb795d3959d8c929f66b3dde6704123ba294e.

| file | SHA-256 |
|---|---|
| `C0003_smoothing.py` | 5505ec1c5479cb3be029031b8658f152a653d7c64d11ba8dd8a7918d83b64f60 |
| `C0003-smoothing.json` | 42479484ddd6b9e79e3152eb2fd2a37a79dda6dbf7a2b1f983041f504af56182 |
| `C0003_superfields.py` | 8428039b471496dc8dd9f09598267ad9de375da55022c096c8d41499fffecd00 |
| `C0003-superfields.json` | a6449a39aba6b2772e3f02c21f5e1e30f65d93893d03efcb0121f0d1b2a9a04c |
| `C0003_externals.py` | 9cc92a1a619e281447a13e6d398cbf43508dafcd523f9cf20bbdf1b85caf8b21 |
| `C0003-externals.json` | 459f2d2d5b8147189061935664c26ff9b69989a29fcd497af1295bd4f95f5c5c |
| `C0003_highorder.py` | 511360738830747ef284ae3000ee94d2aebda53e40778f5bcf76c4c32eac066f |
| `C0003-highorder.json` | 0a31d75beafd02f64777d104bd97f862bac7d4da83a369c230bcc733496903fe |
| `C0003_saturation.py` | 482fd6361b93f8272382499e7d5e272ad6757b3c04fabea80e6c2b928356e234 |
| `C0003-saturation.json` | 2d427fbf0e9b3fb45e6dbf180370cfb226e2c8e1a087fccf7167fa9f9ea09af6 |
| `C0003_Roperator.py` | aca11244aaa229d1282b74208d27d1d6650dffa695911b9565742db9429a5290 |
| `C0003-Roperator.json` | 065c129753c9eb893cb0f3800370b6c4eafea3135059c9264b3bc804a8b5a12e |
| `C0003_bghost.py` | 421acefbf381c95889dea538b04d4b392cec3ff5daf7881871d4fd84d3a8d5f0 |
| `C0003-bghost.json` | 5775a115c937fb0457c6e02a1fb0126230914811cf728d2696aa89e9dfda24f6 |
| `C0003_bghost_r2.py` | 46897a31be90971f762d4cf24bea13570d0c67b019b886592f95ba5681f08650 |
| `C0003-bghost-r2.json` | 99e303706260b8bb384eacbce231a1f55831e8abf00b68f1bb1e994bce6d2ee4 |

