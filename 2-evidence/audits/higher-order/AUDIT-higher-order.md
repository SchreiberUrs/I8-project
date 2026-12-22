# AUDIT-higher-order — independent audit of the three higher-order claims

Auditor: audit-higher-order (Claude Opus session), 30 November 2026, 17:25Z–17:53Z (times from `date -u` on Urs's computer). AI agents under human direction.
Object: T2-higher-order-witness, T2-order-four-condition, T2-order-four-screens (CLAIMS.yaml lines 678–706, release 2026-11-30); two-loop paper §3.4 (sec-equation.tex lines 70–85, PDF p. 17), status row 47 (sec-intro.tex line 98).
T2-counting (audited, G1.1) is used as given.

## Verdict

| Claim | Verdict | One-line reason |
|---|---|---|
| **T2-higher-order-witness** (proved) | **verified with corrections** (minor wording only) | Every sign, unit and grading checks. I derived it myself and checked it in two independent machine models (a concrete BV antibracket algebra with s ≠ 0 and O, C, (S₁,O) ≠ 0; the agent's universal word model replays). The conclusion follows as stated. Wording: "L is even" holds for integer orders (FINDING-007). The limits paragraph can be sharper, and the WZ identities are implied by the rescue itself (FINDING-008). |
| **T2-order-four-condition** (derived) | **verified with corrections** | The weight-24 identity, R₂₄ = Â₂,₁ + (S₁,B₁₈) + b³C in qβ units, sR₂₄ = 0, the ambiguity (S₁,H₁₈) and the quotient are all correct, derived independently and checked in a concrete model. The central-line example is correct, but it proves non-implication only *through consistency*, not "by the order-three equation" in CJS (FINDING-002, should fix). "adm" is undefined (FINDING-006). "Detectors do not transfer by arity" is a heuristic about one mechanism (FINDING-005). |
| **T2-order-four-screens** (proved) | **verified with corrections** | Every number was reproduced by my own code under B4's hypotheses: J₄ ≡ 0; 351/5, −36/5, −63; mass degree 9 and rank 82/82; twists (4,14),(9,9),(14,4) with H¹ = 0; seven directions; Cayley −9. But the flux-model screen cannot fail, because Jacobi holds at all orders for sinh(tz)/t (FINDING-001, should fix). B4's hypotheses are missing from the statement, and the labels disagree (FINDING-003, should fix). The script's "rank" field is set, not computed (FINDING-004, minor). |

No finding is blocking. No mathematical error was found. None of the corrections changes a status. Three of them narrow or reword claim statements: ALERT-order-four-nonimplication.md, ALERT-screens-statement.md and ALERT-witness-wording.md.

## Order of work (independence)

[line withheld: lists the file-name keywords of the scan for blind work; see WITHHELD.md]

## 1. T2-higher-order-witness

**Counting (proved, D1).** T2-counting puts a graph at t^{3L+2j}, with t = ħ^{1/3}. Write β = b(ħκ²)^{2/3} ∝ t², q = (ħκ²)² ∝ t⁶ and β³ = b³q. Order n means β^n ∝ t^{2n}. Then t^{3L+2m} = t^{2n} ⇔ 3L + 2m = 2n ⇔ 9L + 6m = 6n. This is the relative weight: 9 per loop and 6 per unit of β. **The two counting statements agree exactly.** For integer n: L is even, m = n − 3L/2, two loops enter at n ≥ 3 with m = n − 3, and four loops at n ≥ 6 with m = n − 6. RESPONSE-005's table (orders 4–6) is correct. Caveat (FINDING-007): one-loop terms sit at half-integer orders and enter integer orders only through brackets, counted with total loop number two.

**Jacobi consequences, every sign (proved, D2; checked, C1).** The paper's conventions are s = (S₀,·), sS₁ = 0, sS₂ = −½(S₁,S₁) and O = (S₁,S₂). With the shifted degree σ = gh + 1 the antibracket is a graded Lie bracket, and S₀, S₁, S₂ are σ-odd. (P,(P,P)) = 0 for odd P. The β³…β⁶ coefficients of (P, β³O + β⁴C) = 0 give sO = 0, (S₁,O) = −sC, (S₁,C) = −(S₂,O) and (S₂,C) = 0. I also derived each identity directly, for example (S₁,O) = ½((S₁,S₁),S₂) = −(sS₂,S₂) and sC = (sS₂,S₂). Convention note: with s′ = (·,S₀) one gets s′C = −sC on ghost-one C. So "(S₁,O) = −sC" is correct for the paper's s = (S₀,·) and would flip sign under the other convention.

**Witness (proved, D2; checked, C1).** On the ray q = β³/b³ we have ½(P,P) + qM₂ = (β³ − qb³)(O + βC) = 0. The β⁰…β³ coefficients of (P,M₂) are exactly the four identities, so (P,M₂) = 0. Gradings: O has ghost number 1 and weight 6 + 12 = 18 = 9·2 (L = 2, m = 0, n = 3). C has ghost number 1 and weight 24 (L = 2, m = 1, n = 4). Both are brackets of S₀, S₁, S₂, so they lie in every component that the classical curvature occupies (parity with C → −C, form and antifield degrees, Lorentz and translation covariance). **Admissible.**

**Does the conclusion follow?** Yes. The formal system made of counting, gradings and the WZ identities, together with the Slavnov equation at all orders, has the explicit solution (M₂ = −b³(O + βC), all other loop breakings zero, B = 0). So no argument that uses only these premises can derive a contradiction. Observation (FINDING-008): on the ray, ½(P,P) + qM₂ = 0 already implies (P,M₂) = 0. The WZ identities therefore never obstruct any rescue, and the substance of Prop. 3.9 is that the gradings admit M₂ = −q⁻¹·½(P,P).

**"What 'formal' leaves out".** Each listed limit is correct: no nonlocal effective action, matching, forests, measure, cuts or higher-loop anomaly; one fixed ray; further functional relations; and the four-loop coefficient is not a free zero. Suggested additions are in FINDING-008. The genuine Â₂ is pure CJS, independent of S₁, S₂ and b, while M₂,₀ = −b³(S₁,S₂). The genuine one-insertion breaking is linear in S₁. There is also a comma splice to fix.

**Replay and own checks.**
- `check_orders.py` replays byte-identically to counting-check.json, modulo CRLF. It works in the free associative algebra on odd x = S₁, y = S₂, with s modelled as the odd derivation d(x) = 0, d(y) = −xx. This is a valid universal model: the free Lie superalgebra embeds in it, and d agrees with ad S₀ on generators. It asserts the four identities.
- Own `own/bv_witness_check.py` uses a concrete Henneaux–Teitelboim antibracket on even and odd fields of ghost number 0 and 1 plus their antifields, in exact rationals. It passes 49/49 checks:
  - the universal identities for random S₀, S₁, S₂, including (P,(P,P)) = 0, and a wrong-sign control that fails as it should;
  - an s = 0 model;
  - a model with S₀ = x*c, closed S₁ and S₂ solving sS₂ = −½(S₁,S₁), where O, C and (S₁,O) ≠ 0, and all identities and both witness equations hold order by order (β⁰…β⁶ and β⁰…β⁴).

## 2. T2-order-four-condition

**Weight-24 identity (proved under the stated hypotheses, D3; checked, C4).** Expand K = ½(Γ,Γ) at t⁸ and divide by qβ = β⁴/b³:

- classical: β⁴[sS₄ + (S₁,S₃) + ½(S₂,S₂)] contributes b³C, plus parts of sB₂₄ and (S₁,B₁₈);
- two loops: sΓ̂₂^{(8)} + (S₁,Γ̂₂^{(6)}) + (Γ̂₁^{(3)},Γ̂₁^{(5)}) =: Â₂,₁, local after restoration;
- cross term ½·2(βS₁, qB₁₈), coefficient 1.

So K₈/(qβ) = R₂₄ + sB₂₄ with R₂₄ = Â₂,₁ + (S₁,B₁₈) + b³C. **Signs and units are as in Prop. 3.10.**

**sR₂₄ = 0 (proved).** s(S₁,B₁₈) = −(S₁,sB₁₈) = (S₁,Â₂ + b³O), and b³sC = −b³(S₁,O). Hence sR₂₄ = sÂ₂,₁ + (S₁,Â₂). The grade-8 part of (Γ,K) = 0, taken with B₁₈ = 0 and with the restored one-loop curvatures K₃ = K₅ = K₇ = 0, gives sÂ₂,₁ + (S₁,Â₂) = 0. So sR₂₄ = 0. In a concrete model with random B₁₈ and A₂,₁, the identity sR₂₄ = sA₂,₁ + (S₁,A₂) holds exactly, and a wrong-sign control fails.

**Ambiguity and quotient (proved).** B₁₈ is fixed up to a closed H₁₈. R₂₄ then shifts by (S₁,H₁₈). (S₁,·) maps closed to closed, and (S₁,sK) = −s(S₁,K), so the shift depends only on [H₁₈]. The condition is therefore [R₂₄] = 0 in H¹₂₄/(S₁,H⁰₁₈,adm). The subspace "adm" is not defined (FINDING-006).

**Central line Z (proved, formal).** Take M₂′ = M₂ + βZ with sZ = (S₁,Z) = (S₂,Z) = 0; full centrality is not needed. The order-three value is unchanged, (P,M₂′) = 0, and R₂₄ becomes Z, with [Z] ∉ im s + (S₁,H⁰₁₈). It is realised concretely (C4) by a fresh pair (u, u*), Z = u: all identities hold, ½(P,P) + qM₂′ = qβZ at order four, and Z lies outside the window span of im s + (S₁, closed) (rank 140 → 141). **Correct as a formal non-implication.** The headline "not implied by the order-three equation" is wider than this (FINDING-002, ALERT).

**"Weight-18 detectors do not transfer by arity".** The supporting evidence is the length balance 2 + 6j = 3E − 7: E = 9 (ten-leg read) at j = 3 and E = 11 (twelve-leg read) at j = 4. Twelve conserved momenta can span eleven dimensions. This supports "not by arity alone" as a heuristic about one mechanism (FINDING-005).

## 3. T2-order-four-screens

**Replay.** `order_four_controls.py` replays identically to order-four-controls.json (modulo CRLF). B4_four.py and B4_five.py reproduce B4 at W = 20.

**Flux model (checked, exact; own `flux_jacobi_check.py`, 17/17).**
- The model is MOYAL.md M1: [e_k,e_l] = Σ p_n det(k,l)^{2n+1} e_{k+l}. I built the Jacobiator from plane vectors, with no ansatz.
- The model reproduces MOYAL's J₂ = −Δ(10p₂ − 3p₁²) and J₃ = −ΔQ(7p₃ − p₁p₂), up to orientation.
- J₄ ≡ 0 at (1, 1, 3/10, 3/70, 1/280), and the 18 monomial equations force p₄ = 1/280 uniquely.
- Fixture (1,2,3): the p₂² term is 351/5, the p₁p₃ term −36/5 and the p₀p₄ term −63, in the agent's orientation (all signs flip in the orientation [e_k,[e_l,e_m]]). The ordered terms are [1020, 996, 780, −1164, −18660].
- Σ_cyc sinh(tx) sinh(t(z−y)) ≡ 0 for all t, so **the screen holds at every order by construction** and also passes at order three (FINDING-001).

**Rigid Čech checks at W = 26 under B4's hypotheses (checked; own `cech_w26_check.py`, 24/24).**
- *Four fields.* The mass degree is (26 − 8)/2 = 9. The truncated two-chart Čech matrix has rank 82/82, cokernel 0 and H⁰ = 10. In general dim H¹_h = max(0, −h − 1), checked for h ∈ [−8, 11]. At W = 20 the rank is 79/79, as in B4.
- *Five fields, twists.* From B4's L₀ + T₀ = W and L₀ − T₀ = −2 + d/2 (each momentum power adds (½,½), because p = λλ̃), the twists are (4,14), (9,9) and (14,4). By Borel–Weil–Bott on GL₅/P(2,3), each has only H⁰, in either sign convention, so H¹ = 0.
- *Five fields, angular selection.* Under the selection rule (l ∈ {0,1,2}, l > j, l ≡ j mod 2), only (l,j) = (2,0) is forbidden, independent of W.
- *Five fields, target count.* The S₅ Molien series, computed from explicit 5×5 matrices, is [1,0,1,1,2,2,5,4,8,9,13], so the target is c₉ − c₅ = 7. Direct ranks of the symmetric degree-9 mass polynomials on random kinematics mod 2³¹−1 confirm it: 9 generic and 7 on 3D (Gram-corank-one) kinematics. At degree 6 the ranks are 5 and 4, as in B4.
- *Five fields, Cayley contact.* The (G⁴ + G²)(ω²/2) empty-mask coefficient is −9, and G = (L − Λ)/2 kills the angular degree-0 and degree-1 sectors.

**What the screens decide.** Under B4's hypotheses, in the supersymmetry-ghost-leading sector at W = 26, there is no ghost-one Ward class at 4 or 5 physical fields. So no 4- or 5-field read can detect [R₂₄], and order four cannot fail visibly at those arities. The flux item is automatic.

**What the screens do not decide.** They say nothing about 6 or more fields (the 6-field count is only forecast), bosonic ghosts or antifields, the quantum Â₂,₁, or the value of [R₂₄]. They do not decide the order-four condition, as the paper says.

## 4. Text versus evidence

- §3.4 of the PDF matches the source (Props. 3.9 and 3.10 on p. 17). Signs, units and hypotheses in Props. 3.9 and 3.10 match the evidence and my derivations.
- Over-statements: FINDING-002 (non-implication) and FINDING-001 (the "passed" screen).
- Missing hypotheses and label mismatch: FINDING-003.
- Heuristic stated without a label: FINDING-005.
- Undefined term: FINDING-006.
- Wording: FINDING-007 and FINDING-008.
- The status words (proved, derived, proved) are otherwise appropriate. After the corrections, the three claims could cite this audit.

## Findings

| # | Severity | Claim | Subject |
|---|---|---|---|
| 001 | should fix | screens | the flux-model Jacobi screen holds at every order by construction; it cannot fail and also passes at order three |
| 002 | should fix | order-four condition | "not implied by the order-three equation" is proved only formally (through consistency); open in CJS |
| 003 | should fix | screens | B4's hypotheses are missing from the statement; `proved` (CLAIMS) vs "checked" (paper) |
| 004 | minor | screens | the four-field "restriction rank" in the script is set, not computed |
| 005 | minor | order-four condition | "do not transfer by arity" should read "by arity alone" and is a heuristic |
| 006 | minor | order-four condition | H⁰₁₈,adm is undefined |
| 007 | minor | witness | "L is even" holds for integer orders; one-loop terms sit at half-integer orders |
| 008 | minor | witness | the WZ identities are implied by the rescue; the limits paragraph should name S₁-independence and linearity; comma splice |

Alerts: ALERT-order-four-nonimplication.md (002, 005, 006), ALERT-screens-statement.md (001, 003), ALERT-witness-wording.md (007).

## Replay

Everything ran in this session's cloud workspace (Python 3.13, sympy 1.14). It used under 1 CPU-minute in total; nothing was run on the notebook beyond file reads and copies, hashing, a tar of the replay inputs and edits of this folder's records. The commands run from the audit folder `I8-workspace/work/audit-higher-order/`.

```
# agent scripts (copies in replay/, structure kept; replay-inputs.tar sha256 44db6129f45d865e1af27770355302597c1c5b47914df0d8b7ad52fc646cf88e)
cd replay/phase3/work/strategy/agent-A/falsify
python3 -I -B check_orders.py        | diff - <(tr -d '\r' < counting-check.json)          # identical
python3 -I -B order_four_controls.py | diff - <(tr -d '\r' < order-four-controls.json)     # identical
cd ../../../../loop/two-loop-B/work && python3 -B B4_four.py && python3 -B B4_five.py     # B4 at W=20
# own checks (need sympy, numpy)
cd own
python3 bv_witness_check.py     # 49/49  Jacobi identities, witness, signs (concrete BV antibracket)
python3 order4_model_check.py   # 24/24  R24, sR24, ambiguity, grade-8 bookkeeping, central line Z
python3 flux_jacobi_check.py    # 17/17  flux-model J2, J3, J4, fixture, all-order sinh identity
python3 cech_w26_check.py       # 24/24  four/five-field W=26 checks under B4's hypotheses
```

Own files (sha256):
- 36911e6be426f4630e5b6c590ef81f2cc57034599f2ce34a786719d5872c1627 own/bv_witness_check.py
- 2dc14b475aa548dbb913ea93a26f5d63f20bd337220c7c6be77140d2da488461 own/order4_model_check.py
- cbf88fe69767fc9cd36e23ec257405f4f68dfb3c109b85b200802ee3c736c1a2 own/flux_jacobi_check.py
- a9f154852a3701bad28b63a0068261556382bfed6412b56335e38f2fee7a1299 own/cech_w26_check.py
- (logs in own/*.log)

Inputs (release, read only; sha256):
- b96a8e782b3b9240077044c5c6157dec6738956cf7110f6698f76c8310e3a5aa 2-evidence/CLAIMS.yaml
- a9ec58e5354267d40b17ab2edf349b08c13cdb99027c8de84ca405c8d7326c2f 1-papers/I8-two-loop-paper.pdf
- 8b195fe735f1611d9246d88266228057288d3b959db1d06a5aebca3ec23306b1 1-papers/src/two-loop/sec-equation.tex
- 2f08940592bcf897161fb0686e2875759b4112829eba456383c7878764591236 1-papers/src/two-loop/sec-intro.tex
- 5862e97b90cd3baa5c38151a0e5050254b1c235337cc52956b669450ec1055fc 1-papers/src/two-loop/sec-setting.tex
- c005cb02e45b4f5fb6e4b817c3fa130c0e1690f0419633f83c50b44683c40edc …/agent-A/outbox/RESPONSE-005.md
- 5a2a622593a1edc2853ec0fedb15a7e16fb54e4f5e8d309709869c71a93947f0 …/agent-A/outbox/RESPONSE-007.md
- b9208ccb96b6e45270f9d13ff0596107cac1c65a8550e254a0e398007f3d155a …/agent-A/falsify/check_orders.py
- 0c014fa7f9d3ce55399fb33d5ff945a2d4f85a207279b2feb536b30f4b6232c0 …/agent-A/falsify/counting-check.json
- 8ad2dd6ed3c419eb4f2ac668a7ecf2fb26e7192b7ca1338d9218d1f5d6eb5c06 …/agent-A/falsify/order_four_controls.py
- 200e368d7efe0646d5e41c3dadba5ba0981d992fe5054912131e6714be6ba55c …/agent-A/falsify/order-four-controls.json
- 763328edfffcdf5cec60997ab9a9a996ec8ab23bed2fce1df94e1bf940d89de0 …/two-loop-B/outbox/REPORT-B-0004.md
- 4a60650d4d5b675170aa3cce9fdc3c1f9559a321e9839238b9f5a203f472c6e9 …/two-loop-B/outbox/NOTE-B-0004-1.md
- 01bf0bdeb0abba77ae5fc634d28977f594c2d93a0cdef054e5dd0b85cc6c7024 …/two-loop-B/outbox/NOTE-B-0004-2.md
- ad9afe254ad5f90c5bc6d66481375ed8ac3c25477ac02fa7661be2739da311a1 …/two-loop-B/work/B4_four.py
- 7ecf2da36b56c546376315342b302ef1222c1905388a0a982021a0d5d174dba6 …/two-loop-B/work/B4_five.py
- 0221af69eba0ed2b64ecc3dfc39dfdc0eb1e2985ec8926cf7a476a807414da7c …/two-loop-B/work/B2_charge_bridge.py
- 0f29281d8c3d061955918844d5aea53fe77bbc27b58c25f409db181ba27f838e 2-evidence/exploratory/moyal/MOYAL.md
- 1aec364160f43cdce9a4834a36412895bf6c324c0cb1d55661defb7a1a3e8eb3 2-evidence/audits/AUDIT-paper3-g1.md

## Scope and labels

- *Proved (by hand) in this audit:* D1–D3.
- *Checked, exact:* C1–C4. C3's kinematic ranks are mod 2³¹−1; all other checks are over Q.
- *Conditional:* the screens are conditional on B4's structural lemmas, which I took as inputs and did not re-derive (polynomial helicity locality, kinetic depth, stationary return, the K4 Ward line, the flag-bundle presentation, Gram transport).
- *Not done:* I did not audit T2-counting or T2-class-equation beyond the agreement check, and did not re-derive B4's W = 20 lemmas. I computed no quantum quantity, and none of the three claims supplies one.
