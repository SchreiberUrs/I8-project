# REPORT-D-0003 — P_int at two loops in CJS; input (i); Route-2 class

Track D (Claude worker), 20 Nov 2026. Instruction: INSTR-D-0003 (issued 10:55Z). Plan note: NOTE-D-0003-1 (posted 11:13Z).

## Verdicts (first)

**D3.1 (two-loop check of Lemma P step 4): passed in the subsector tested. Plane prescription identically 0 in ε in 6 of 6 gauge cases. Ambient strict fails at O(ε). A regulator mutation fails at O(ε).**
- **Subsector.** I used the smallest Ward-closed, genuinely two-loop CJS subsector I could find: the O(λ) part of the gravitino-sector graviton two-point function from the CJS torsion-squared four-gravitino contact term λ e S_{a,μν}S^{a,μν}, with S_{a,μν} = ψ̄_μΓ_aψ_ν − ψ̄_νΓ_aψ_μ. The graphs are the "glasses": two gravitino bubbles joined at the contact vertex.
- **Weight.** With the coupled weight [det Gram(P_W l₁, P_W l₂)]^(−ε), the two loops do not factorize. The Ward identity then requires that one-propagator subloops in l₁ at fixed l₂, under an anisotropic weight, vanish by scalelessness and H-shift invariance. That is Lemma P steps 3 and 4 at two loops.
- **Results.** All exact over Q(ε), at N = 10 (k = e₁) and N = 9 (k = e₁ + e₂):
  - plane: **0** in every gauge case;
  - product-of-one-loop-weights variant: 0;
  - ambient strict: O(ε);
  - "plane-B0" regulator mutation, which drops the O(ε) l₁–l₂ angular correlation and is not a genuine weight: fails at O(ε). So the identity is sensitive to the coupled moments, and the true coupled weight passes.
  - vertex mutation (spin-connection sign): fails at ε = 0;
  - non-gauge controls: nonzero, and plane ≠ factorized at O(ε). This shows the coupling is live.
- **No failing term at N ≥ 2.**
- **Limitation, stated plainly.** This topology has no overall two-loop pole, so the ambient violation stays O(ε) and does not become a finite local term. Relabelling across overlapping chains (sunset or kite) and the I8-type pole are not tested. Those need the gravitino–three-form Pauli sector or internal graviton exchange, with kite IBP at numerator rank 8 (successor D4.1).

**D3.2 (input (i)): partial. The cubic vertex identity is checked exactly; a full check is not possible from track A's modules; one important flag.**
- **Checked exactly.** {S₂, S₃} = 0 in the ψψ-(diffeomorphism ghost) sector for the cubic gravitino–graviton vertex actually used in D2/D3, including the Γ·ψ gauge fixing:

  V(q, k, H_ζ) = K₀(q+k)T + T̄K₀(q).

  - T and T̄ are exactly the Lie derivative plus the compensating local-Lorentz rotation of ψ and ψ̄, with universal rational coefficients.
  - The identity holds exactly in integers on fresh random configurations.
  - With the spin-connection sign flipped, no coefficients fit.
- **Missing for (S, S) = 0 at cubic and quartic order, with antifield-quadratic terms.** Track A has no action-functional or antibracket implementation. A5 specifies the action by equation numbers in Michishita (arXiv:1606.08171); only the E, D, V polarizations are executable. The full check is the CJS closure computation and takes days (THEORY-D3 §3).
- **Flag.** A5's matched-scheme action is S_D = S₂ + ΠU in the B-0003 continuation, and REPORT-B-0003 already found ½(S_D, S_D) ≠ 0 from valence 3. Lemma P covers the **strict** action with the scalar plane weight, not S_D. Any S3-based use of "P_int" must say which action it used.

**D3.3 (Route 2, PDFs read): still (c) undecided, but sharpened.**
- **Costello §9, verified in the text.** On R × C², each loop order allows exactly two deformations, both absorbed into the couplings (e, δ). The Ω-background image of S₁ is therefore at most a coupling reparametrization.
- **RSW grading.** In RSW's theory, made Z-graded by giving g degree 6, the leading component γ∧c₄(∂∂μ) of tw(S₁) has BF degree −2, outside RSW's perturbative lattice (≡ 0 mod 6). The twisted theory's own loops can neither generate nor require it.
- **Consequence.** b cannot be fixed by bulk twisted consistency through that component. A viable Route 2 must go through twisted M5 anomaly inflow, or through higher stair components of degree ≡ 0 (mod 6).
- **Still open:** whether the class itself is Q-exact (a Gelfand–Fuks computation).

---

## D3.1 details
Method:
- Each loop's bubble one-point function j_c(l, x) of S (605 components) is an exact integer polynomial in (l, x). It is obtained from modular evaluations: 7 primes ≡ 1 (mod 4), CRT, with a 6-versus-7 stability assertion. Only the even l-degrees 0 and 2 survive.
- Coupled moments come from Lemma M (THEORY-D3 §1, checked in `d3_moments_check.py`). Under the coupled weight, the angle between l₁W and l₂W is distributed as in r = N − 2ε dimensions. The resulting (2,2) transverse moments A δδ + B(δδ + δδ) have B = R(N − r)/(rN(N−1)(N+2)), which matches THEORY-D1's K⊗Q rule at ν = r.
- Radial and Feynman-parameter factors are exact Pochhammer ratios.

| case (N = 10, k = e₁) | plane | factorized | ambient strict | plane-B0 (mutation) |
|---|---|---|---|---|
| gauge 1 | **0** | 0 | 1055047680 ε²/(ε−5)² | 19537920 ε/(ε−5) |
| gauge 2 | **0** | 0 | 6635520 ε(209ε+288)/(ε−5)² | 32759808 ε/(ε−5) |
| gauge 3 | **0** | 0 | 13271040 ε(179ε−144)/(ε−5)² | 36913152 ε/(ε−5) |
| gauge 4 | **0** | 0 | −1327104 ε(65ε+1152)/(ε−5)² | −36298752 ε/(5(ε−5)) |
| non-gauge control | −98304(3686483ε−18685728)/(5(ε−5)) | −1836881805312/25 | −1327104(13805ε²−288000ε+1384128)/(ε−5)² | −24576(15006433ε−74742912)/(5(ε−5)) |
| vertex mutation (ω → −ω), gauge | −12976128(108ε−569)/(5(ε−5)) | −7383416832/25 | −147456(1431ε²−3348ε+50072)/(ε−5)² | −8192(554599ε−2703888)/(15(ε−5)) |

Row notes:
- Non-gauge control: all four prescriptions tend to −1836881805312/25 at ε → 0.
- Vertex mutation: all four tend to −7383416832/25 ≠ 0 at ε → 0.

| case (N = 9, H = span(e₁,e₂), k = e₁+e₂) | plane | factorized | ambient strict | plane-B0 |
|---|---|---|---|---|
| gauge 1 | **0** | 0 | −169869312 ε(70ε+9)/(ε−5)² | −1519386624 ε(2ε−9)/(11(ε−5)²) |
| gauge 2 | **0** | 0 | −21233664 ε(4265ε−108)/(ε−5)² | −11270651904 ε(2ε−9)/(11(ε−5)²) |
| non-gauge control | −1179648(6854340ε²−66855725ε+163523448)/(11(ε−5)²) | −262144(2841359ε²−27517968ε+66895956)/(ε−5)² | −5308416(31205ε²−691560ε+3303504)/(ε−5)² | −73728(111656146ε²−1078631777ε+2616375168)/(11(ε−5)²) |

Row note: the N = 9 non-gauge control tends to −17536373489664/25 in every prescription at ε → 0.

Reading:
- The coupled plane weight keeps the two-loop identity for every ε.
- So does the factorized product weight. It is also a genuine, shift-invariant weight, but it fails relabelling invariance in graphs with a common chain, so it is not a candidate prescription.
- A moment set that is not a weight (plane-B0) fails at O(ε). So the zero tests the consistency of the coupled moments, not only the vertex.
- The ambient prescription fails at O(ε), through the strict-trace versus D-measure mismatch in each bubble.
- At N = 10 the factorized control is ε-independent, as for one loop with dim H = 1 (REPORT-D-0002). The coupled plane control is ε-dependent. The difference is the B term, which is non-zero only for the coupled weight.

Before settling on S, two other CJS contact bilinears were tried and rejected as non-discriminating:
- the G-current J = ψ̄Γ^(6)ψ + 12ψ̄Γ^(2)ψ: odd Γ count, so the even integrand needs an 11-index ε-trace and vanishes for gauge modes;
- the rank-5 contorsion bilinear ψ̄Γ^{νρmab}ψ: its covariant one-point function vanishes, so every gauge case was 0 in **every** scheme, ambient included.

I report them so that nobody mistakes such zeros for a test.

## D3.2 details
- **Exact identity** (`d3_vertex_ward.py`). Coefficients are fitted on 3 stacked random configurations (rank 10 of 10), rationalized, then verified exactly on 3 fresh configurations:
  - T = −32[(ζ·q) + k_μζ_ν + ⅛(k_aζ_b − k_bζ_a)Γ^{ab}];
  - T̄ = 32[(ζ·(q+k)) − ζ_μk_ν + ⅛(k_aζ_b − k_bζ_a)Γ^{ab}].
  - With the ω-sign mutation, the best fit has residual 1.2·10³: no transformation in the ansatz works.
- **What a full (S, S) = 0 check needs** (THEORY-D3 §3):
  - all cubic and quartic terms of the gauge-fixed BV action: vielbein with Lorentz ghosts, gravitino with SUSY ghost, three-form tower, non-minimal pairs;
  - the antifield-quadratic terms K_ψK_ψE, K_λK_ψD, K_λK_λV;
  - an antibracket with Euler derivatives;
  - exact 11D Fierz identities.

  None of this exists as code in track A (`A0005-rules.md` is prose with equation references; `A0005_open_vertices.py` and `A0005_source_sewing.py` give only E, D, V polarizations). Status: **open**.
- **Flag (project-internal literature, not re-verified).** REPORT-B-0003 found for S_D: valence 3, +i/6; a nonzero valence-4 failure; and a valence-5 constant-ghost test, −ε/4 + ε²/2.
  - Interpretation (heuristic): in a DR-type matched scheme, a nonzero Δ_D is the expected carrier of the anomaly A₂, not a failure of P_int.
  - But Lemma P and the D2/D3 checks apply to the strict action with the plane weight only.

## D3.3 details (THEORY-D3 §4)
Sources:
- Costello, arXiv:1610.04144v1 (sha256 55a5c7195d8f750d77a00037a7fb4eeda63f9767a7b301d0c1187241c0d9ddb6);
- Hahner–Paquette–Raghavendran, arXiv:2506.02246v3, SIGMA 21 (2025) 100 (ea1d0b7aaba4bf54a7675cb2e1438a084be3c6507857ae1d12f1d3aaac9a26fd);
- Elliott–Williams, arXiv:2008.02302v1 (a78e975465a114f99d6b7d7b4e740751ff7d44265c3b0ce87083d95944939f19);
- RSW, arXiv:2111.03049v1 (4c134b7b…).

Metadata only.

1. **Literature.** Costello, Theorems 9.0.2–9.0.3:
   - there are no anomalies;
   - each loop order has two deformations, absorbed by e ↦ e(1 + λ₁δⁿe^{−n}) and δ ↦ δ(1 + λ₂δⁿe^{−n});
   - §7 identifies the 7D coupling with the 11D Planck length and then ignores it.

   **Inferred:** Route 2 via the Ω-background sees S₁ only as a coupling map.
2. **Literature.** In HPR the twisted↔physical map is a "stair" quasi-isomorphism. The minimal twist's field-strength theory has the E(5|10) minimal model with no central extension. tw(S₁) is the pullback along the stairs, including higher L∞ components.
3. **Derived (counting).**
   - BF degrees are β −5, γ −4, μ −1, ν 0, with form degree 6. So J has degree −6, S_BF degree 0, and γ∧c₄(∂∂μ) degree −2.
   - RSW's perturbation theory, Z-graded with deg g = 6, stays in degrees ≡ 0 (mod 6). Their own loops therefore never generate or require the degree −2 component.
   - Caveat: stair components with two γ's (degree −6) are not excluded.
4. **Literature.** Elliott–Williams supply the Gelfand–Fuks technology: anomalies of holomorphic Poisson BF theory on C^{2n} × R^m form a class in H^*(h_{2n}), which vanishes for m ≤ 6. It is to be applied to divergence-free formal vector fields on C⁵ with the β, γ, ν modules.
5. **Open.** The class itself.

## Successors
- **D4.1 (two-loop pole topology).** The gravitino–three-form Pauli-coupling sector at O(g²): sunset plus kites, background insertions on all lines, and the background-covariant 3-form gauge fixing. Its ghost tower decouples at this order. Requires kite IBP (triangle rule) for numerators up to rank 8 in exact ε, on top of Lemma M's strict O(N) reduction.
  - In this test the ambient violation should be a finite local term at ε → 0, and the plane result identically 0.
  - Estimated 1–2 sessions.
- **D4.2 (input (i)).** Implement the Michishita BV action to quartic order and the antibracket with exact Clifford numerics. Check (S, S) = 0 sector by sector, starting with the SUSY-closure term K_ψK_ψE at lowest valence. Estimated several sessions. Alternatively, accept Michishita's theorem as input, which is the current status.
- **D4.3 (Route 2).**
  - (a) Twisted M5 anomaly inflow: the holomorphic twist of the (2,0) anomaly against tw(C∧I₈). This is the only route the grading leaves open for fixing b.
  - (b) The Gelfand–Fuks class of item 5.

## Files (`two-loop-D/work/D3/`) and hashes
`SHA256SUMS.txt` lists all files; `sha256sum -c` passes on the device.

| file | role | sha256 |
|---|---|---|
| d3_glasses.py | D3.1 main test (N = 10) | 8cc99252949d34ecf1992aa32cd577290f69852964954d07c7909dc12149d576 |
| d3_glasses.out / .log | results; printed result sha256 2de503b96d1fd6caf2bde8add77b09cf621286650fdb4c28b81e705b9701b746 | cbcce6a0… / 2f022403… |
| d3_glasses_n9.py | N = 9 variant | 72317a678681451ec25006dd4b93c3fa70d367753525a8a93cb9908ab42b1c4d |
| d3_glasses_n9.out / .log | results; printed result sha256 a8ffcdf7172c1ec9733c231ab34781697a39ae4faea72bc82f42b7678dd1df33 | 4278f6ea… / 0a2d3cd9… |
| d3_moments_check.py / .out | Lemma M checks; printed result sha256 5cbf937acf49e59b3199c1585724ef996edcede712c52b5d023b4cf4c33dec15 | aa8041d5… / 76d4f5db… |
| d3_vertex_ward.py / .out / .log | D3.2 exact vertex identity; printed result sha256 6daab5a01a8be17b9673d1b951b56c9bf8d68567b46c4d88891aa4ece8efd1a0 | 74eb305ab7349884c96b074a3a90ed93eb4165f36750b30a1d61c13795a19755 / 795d83dd… / 0f06e225… |
| grav_rs_loop.py, cliff11.py | gravitino rules (unchanged from D2) | d6e79e93…, e5f38e3a… |
| THEORY-D3.md | Lemma M, subsector argument, input (i), Route 2 | 4d535536550092dc0d8b563d1f2d7c5fdff6dbc1647c0956393fa22a95aee32e |

**Replays.**
- `d3_glasses.py`: one case re-run in a fresh directory after its last edit, which was a docstring-only change; it reproduces log line 1 exactly. Full run: about 9 min (sandbox, one process).
- `d3_glasses_n9.py`: about 5 min.
- On the device: `d3_moments_check.py` (seconds) and `d3_vertex_ward.py` (under a minute) were re-run, and their printed result hashes match the sandbox: 5cbf937a… and 6daab5a0….
- The first device replay of `d3_vertex_ward.py` gave a different result hash, because the output contained float least-squares residuals whose low digits depend on the BLAS. Those floats are now recorded only as booleans (residual < 10⁻⁶; mutation residual > 1). The exact content was identical on both machines.
