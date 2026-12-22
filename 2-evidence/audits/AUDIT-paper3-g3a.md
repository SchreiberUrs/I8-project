> Editorial note (release of 22 Nov 2026): copy of the audit report `work/audit-paper3-g3a/AUDIT-paper3-g3a.md` from the project workspace; the same file is at `two-loop/phase3/work/audit-paper3-g3a/AUDIT-paper3-g3a.md`. Paths in the report are relative to the workspace, which `two-loop/phase3/` mirrors; paths beginning with `I8/` refer to the release. Absolute local paths and passages about private correspondence are replaced by relative paths or bracketed markers (see `two-loop/phase3/README.md`). The report text is otherwise unchanged. The auditor was a single AI agent; no human expert has reviewed the report.

# Audit G3a of paper 3: normalization of the cancellation condition, χ₉, and the string-side checks

Auditor: a fresh Claude agent (Cowork), not involved in tracks A/B, the strategy memo or audit, the six-particle agent, or the paper-3 writer. Brief: `BRIEF-audit-paper3-g3a.md`. This session resumed an interrupted one (handoff `handoffs/20261119T1700Z-device-offline.md`); work period 19 Nov 2026, about 15:30–16:35Z and 17:40–18:40Z. I wrote only in `I8-workspace/work/audit-paper3-g3a/`.

**Draft audited.** Fresh snapshot of `work/paper3/src/` (including `main.pdf`) taken at **17:41Z** into `inputs/paper3-snapshot-20261119T1741Z/` (hashes in `inputs/SNAPSHOT-20261119T1741Z-SHA256.txt`). Contrary to what I was told, the draft had **not** changed since the 16:31Z snapshot: all 16 files in `src/`, including `main.pdf` (`2dbeea60…f1`), are byte-identical to `inputs/paper3-snapshot/` (16:31Z) and to the G2 auditor's "17:01Z" snapshot. The only new file in `work/paper3/` is the controller's `AUDIT-CORRECTIONS-QUEUE.md` (17:38Z). G1 and G2 corrections are queued but not yet applied. Every "Old" string below occurs verbatim in the 17:41Z snapshot, checked by `scripts/check_old_strings.py`. I re-checked the live files just before delivery (§7).

## 1. Verdicts

| Item | Verdict | One-line reason |
|---|---|---|
| **G3a.1** Normalization of the scalar condition | **(b) verified with corrections** | All numbers rederived independently and both replays (Gate A2, B2) pass. Corrections: status labels, naming the coupling routes and literature, the unit description of h₂, and making explicit that b is matched to M-theory. |
| G3a.1′ Separate claim `T2-normalization` (status verified) | **Justified, with an amended statement** | The constants are unconditional in their stated conventions and were rebuilt independently (B2). Only their use needs χ₉ = 0. After this audit the status can be "audited". The statement must name the conventions and the imported literature inputs, and the dependency should be reversed (§5, Y1). |
| **G3a.2** χ₉ reductions | **(b) verified with corrections** | "Undecided" is correct. The paper overstates the reduction: CHI9 treats the weaker, proof-relative χ₉^restr, and the seven-field system is one sufficient route only, not an equivalent one. The 2,234/1,472 bounds hold only "under the archived extension hypotheses". I checked them as arithmetic on imported inputs, not re-derived (see G2.3, NOTE-B-0005-9). That class-level tests do not need χ₉ while the scalar comparison does: verified. |
| **G3a.3** Six-particle check | **(b) verified with corrections** | The combination is well posed, the IIB normalization cancels, and the combination vanishes exactly. Independently recomputed: kinematics; the hexagon moment (as a polynomial identity); the four-point calibrations; d₃/d₂ from Green–Wen eqs. (3.28)–(3.33); the 25-channel selection rule; a second route to B₂. The Spin(7)/SU(8) row construction was only replayed. The IIA = IIB argument was checked as an argument. Corrections are wording and precision. |
| **G3a.4** Normalization follow-up | **(b) verified with corrections** | b_Z = 3/16 two ways, and N = 3/16384 from genus one and from genus two. N uses no eleven-dimensional input. Additional finding: the genus-two zero m₃₅ = 0 reproduces B₂ directly, without d₂. The genus-three identification therefore rests on the Green–Wen modular relation. |
| **G3a.5** Interpretation in paper 3 | **(b) verified with corrections** | The paper correctly disclaims the compact quantum-source comparison, the ambient lift (the P6 gap) and any evidence for cancellation. It should add three things: the lower identifications are now *confirmed on this state*; the confirmation concerns one six-particle component (it does not show that H⁽²⁾, H⁽³⁾ vanish as classes); and genus three uses Green–Wen's hypothesis. |

**Released claims.** I found no error affecting a released claim. `T2-cancellation-condition` (μ = −2, q₂ = π⁶ℓ_P¹⁸Λ(P_unit)/442368) is correct in its stated conventions. Two provenance defects in released files do not change any number (§3.1, R1–R2). They should be fixed at the next release.

## 2. G3a.1: normalization of the scalar cancellation condition

### What was checked and how

1. **Replays of both computations** (copies only; originals untouched).
   - `REPLAY-GATE-A2.py`: copied to `replays/gateA2/`. The only change is an absolute path to `certificates.zip`, because the shipped relative Windows path does not resolve here; see R2. It passes: 3,872 Clifford checks, μ = −2, g₀ = −1/8, ξ = 2, σ = 1/2, t₀ = 1, K₄ = 32, A mod 1009 = 950, and the signed-decimal SHA-256 `c406634d…a839b1`. The output equals the released `A2-EXACT-RECEIPT.json` in every key except the script-hash entry.
   - `replay_B2.py`: copied to `replays/B2/track/work/`. Changes: PUBLIC path only, plus a Python 3.10 shim for `hashlib.file_digest`. It prints `PASS: mu=-2, cancellation=pi^6*lP^18*A/442368, normalized loop target=160875*A`, and its certificate equality assertion holds.
2. **Independent exact rederivation** (`scripts/g3a1_normalization_check.py`, sympy; it imports nothing from the audited replays). Re-run this session on the device: N1–N12 pass. The receipt is byte-identical to both receipts from the interrupted session (`receipts/g3a1-receipt-*.json`, SHA-256 `4bdfad04…6c`).
   - 442368 = 96³/2; 384³/2 = 28311552.
   - CPY convention 2κ² = (2π)⁵ℓ₁₁⁹ versus Polchinski 2κ² = (2π)⁸ℓ_P⁹ gives ℓ₁₁⁶ = 4π²ℓ_P⁶, so α = ℓ₁₁⁶/384 = π²ℓ_P⁶/96.
   - q₂ = −μα³A = π⁶ℓ_P¹⁸A/442368, equivalently ħ²κ⁴A/(7247757312π¹⁰).
   - BDDPR pole prefactor with κ_B = 2κ₁₁ (hep-th/9802162 eqs. (2.1), (2.14), (4.3); verified directly in the interrupted session): H = π¹⁴ℓ_P²⁷/555984000. Removing the four-point tree coupling gives h₂ = π⁶ℓ_P¹⁸/71165952000, and Q = q₂/h₂ = 160875A.
   - From the released integer A (1328 digits, negative): 160875A ≡ 38, 454, 50582 mod 1009, 1013, 65537 (`scripts/g3a_misc_checks.py`, M1).
3. **First-order matching of b to the R⁴ coefficient** (N7–N9, N12). Three routes give the same absolute value, and a fourth fixes its origin.
   - **CPY route**: 1804.00949v3 eqs. (1.1)–(1.3) and footnote 9 give α = ℓ₁₁⁶/384.
   - **GPW route**: 1412.5073 eqs. (2.1)–(2.7) give a = π²ℓ_P⁶/18432, β = 384a = π²ℓ_P⁶/48 and α = 192a.
   - **Topological route** (HLS 0810.2685 eqs. (2.9)–(2.15)): β_HLS = (2π)²ℓ_P⁶. The coefficient of C∧X_raw is −π²ℓ_P⁶/48, equal to GPW's −384a in sign and size; in the positive-CFF convention the coefficient of C∧I₈ is −(2π)⁶ℓ_P⁶, i.e. the coefficient of C∧I₈ is fixed by T_M2·2κ².
   - **Origin of α**: Green–Gutperle–Vanhove (hep-th/9706175) and Russo–Tseytlin (hep-th/9707134) identify the eleven-dimensional R⁴ term with the lift of the IIA one-loop term. With R₁₁ = g_s√α′ and ℓ_P⁶ = g_s²α′³, the eleven-dimensional stu coefficient π²ℓ_P⁶/96 equals 4ζ(2)(α′/4)³g_s². The one-loop/tree ratio is π²g_s²/(3ζ(3)), and 192 times the Gross–Witten coefficient equals the Virasoro–Shapiro tree coefficient 2ζ(3)(α′/4)³.
   - GGV and RT do not by themselves fix an absolute κ₁₁ normalization; the absolute value enters through this ratio and the tree normalization.
   - In the paper's notation β = b(ħκ²)^{2/3}: b = 2^{1/3}/(1536π^{10/3}) for the unit C∧X_raw source (B2's S₁ convention) and half of that for the amplitude-normalized parameter.
4. **Consistency with the released 3/10.** CPY's (ℓ₁₁¹²/491520)/(ℓ₁₁⁶/384)² = 3/10. In Planck units this is π⁴ℓ_P¹²/30720 = (3/10)(π²/96)²ℓ_P¹², which is also the genus-two string value (24/5)ζ(2)²η⁶q² in the circle table.
   - Caveat: this ratio is invariant under a change of length unit. It tests the Einstein-relative amplitude normalization (an overall factor on the corrections would show) but not the ℓ₁₁ ↔ ℓ_P conversion; the CPY/GPW/HLS agreement tests that conversion.

### Findings

- **F1.1 (wording).** Prop. 4.4 states q₂ without saying that b is the M-theory-matched value. The number π⁶ℓ_P¹⁸/442368 is (π²ℓ_P⁶/96)³·2, so it presupposes that match. See C6.
- **F1.2 (status).** The constants are now independently rebuilt (B2) and audited (this report); the tag "[released as derived, unaudited]" applies only to the conditional implication. See C2 and C5.
- **F1.3 (citation).** "a second published normalization" should be named (GPW). The R⁴ coefficient should carry its literature origin (GGV/RT via CPY) in §4.3 and Appendix B. See C7 and C21.
- **F1.4 (unit).** h₂ is the ε-stripped coefficient of the BDDPR **pole**; calling it a "finite … residue prefactor" invites the misreading that Q is a pole residue. B2 says explicitly that h₂ only fixes a unit. See C8.
- **F1.5 (nit, outside G3a).** App. B, row "Two-loop pole": "(σ₂³, σ₃²)" with σ₃ undefined. The coordinates (219/2, 1261) hold for (σ₂³, (stu)²); with σ₃ = s³+t³+u³ the second coordinate would be 1261/9 (M3). See C22.
- **Split into `T2-normalization`.** Justified. The constants are a calibration that is convention-specific but unconditional, and they now have two independent constructions plus an audit, matching the vocabulary's "verified" (or "audited"). Keeping them inside the derived, χ₉-conditional `T2-cancellation-condition` hides that difference. Two changes are needed (Y1):
  - the dependency runs the other way: the conditional claim uses the constants;
  - the statement must say which conventions (Gate A2 charge-volume orientation, unit quintic P_unit, Einstein-relative amplitude) and which external inputs (the M-theory R⁴ coefficient, the BDDPR prefactor) it rests on.

## 3. G3a.2: the χ₉ reductions

**What the sources prove.**
- **Gate A2 (A′1)** defines χ₉ = π₁₀[(S₁,S₂)] ∈ H¹(C≤10) and reduces it to the rank test (9): rank M₉ = rank[M₉ | o₉]. M₉ and o₉ are specified, not assembled. A filtered countermodel shows that reduced feasibility cannot imply χ₉ = 0 (replayed: ranks 3 and 4).
- **CHI9** (verdict X4(c)) works with a **weaker, proof-relative condition** χ₉^restr = χ_E = [Eπ₁₀O] ∈ im E / E d̄ C̄⁰ (CHI9 §3, eq. (4)). This condition is implied by χ₉ = 0 and is what the ten-point scalar row needs. CHI9 reduces it to the rank test (18), again specified but not assembled.
  - CHI9 §6 then identifies the seven-field membership (13)/(14) as **"one route. It might be stronger than the detector needs."**
  - Eight and nine fields need compatible lower tails (§7).
- **CHI9-SEVEN** (outcome (c″)): J₇u + U₇h = a₇ is undecided. The archived certificates prove existence of the regular Ward primitive but do not serialize it, and an eight-hour reconstruction did not complete it.
- Nothing later decides χ₉. A12 and NOTE-B-0008-1 both say explicitly that the detector argument "does not require deciding χ₉".

**Bounds.**
- Arithmetic: 184 + 941 + 1106 + 2 + 1 = 2,234 and 340 + 418 + 3 + 1 = 762, so 2,234 − 762 = 1,472 (= 2231 − 761 + 2, B5's form).
- `REPLAY-CHI9.py`, run from a copy, reproduces the released `EXACT-RECEIPT.json` byte for byte (`eb1b0f53…a3`). However, its `sizes()` only adds the imported numbers: "Seven bounds imported from stated Gram-extension hypotheses".
- The upper bound 2,234 comes from the archived angular-target counts under the extension hypotheses G1/G2 and Δ-injectivity. The lower bound 762 rests on the 339/340-square exact minors and the 418-square minor mod 1009 in `work/two-loop/chi9-seven/` (private, about 2 GB, python-flint). I did not replay those: python-flint is unavailable on this device, and the brief limits heavy computation.
- The G2 audit (G2.3) flagged an unresolved inconsistency on the **same** 2231-dimensional target (NOTE-B-0005-9: 1451 + 783 = 2234 > 2231). These bounds are therefore *quoted correctly but scoped*; they are not independently re-derived here.

**Class-level versus scalar.** Verified.
- The class equation [Â] = −b³[O] lives in full H¹(C).
- Lemma 4.3 excludes cancellation if π₁₁[Â] = 0, for either value of χ₉.
- Theorem 4.9 needs no χ₉. Its row f satisfies fM = 0 on all ambient boundaries through eleven slots, so cancellation X = sB gives f(r₉π₁₁Â) = −b³ with no restoration hypothesis.
- The scalar row Λ∘ℜ descends only on ker π₁₀ (Gate A2 (6)), so it needs χ₉ = 0, or only χ₉^restr = 0 by CHI9, or Gate A2's affine-fiber test (10) on the sum Â + b³O.
- One terminology trap: the "two-loop detector" in CHI9 and in the released item `open-chi9` is the **Gate A2 ten-point scalar row**, not the nine-plane detector of Theorem 4.9.

**Findings.**
- **F2.1.** §4.4's "reduced the question to explicit polynomial Ward/BV lifting problems" should say that it is χ₉^restr that was reduced, and that the problems are specified, not assembled (C9).
- **F2.2.** The seven-field system should be described as a sufficient route, not an equivalent one (C9).
- **F2.3.** The 2,234/1,472 bounds lack the qualifier "under the archived Gram-extension hypotheses" (C9; also public `open-chi9`, P1). C9 includes G2's parenthesis on NOTE-B-0005-9 so that the two audits' edits do not collide.
- **F2.4.** Add the precision on what the scalar comparison actually needs (C10).

### 3.1 Released-archive provenance (no claim affected)

- **R1.** `2-evidence/two-loop/gateA/A2-MANIFEST.json` and the `hashes` block of `A2-EXACT-RECEIPT.json` record `GATE-A2.md` = `ee1ebde2…` and `REPLAY-GATE-A2.py` = `2a22478f…`. The released files, both unpacked and inside `2-evidence_26-11-17.zip` (`3e5354e4…`), hash to `153863c8…` and `9bc3d252…`. The manifest predates a release-time edit (consistent with the `<home>`/`<workspace>` path redaction). Track B's later certificate records the released hash. Recommend re-recording the manifest or adding a note.
- **R2.** The shipped `REPLAY-GATE-A2.py` sets `PUBLIC=Path(r'I8/2-evidence\order-three-code\certificates.zip')`. This resolves only on Windows and only from the folder containing `I8/`. Recommend `HERE.parents[2]/'order-three-code'/'certificates.zip'`.

## 4. G3a.3–G3a.5: six-particle check, follow-up, interpretation

### 4.1 Replays

From copies in `replays/sixp/` (mirrored layout so that the pinned relative paths resolve):

- `python -B replay.py` verifies all pinned inputs and primary-source hashes. It recomputes and matches `exact-results.json` (17 s, Python 3.10.12): verdict pass, `test_over_pi6 = 0`, NS 3/131072, ZZ 3/16384.
- `python -B replay_followup.py --verify-receipt` matches `followup/result.json` (2.5 s): b_Z = 3/16, genus-two normalization 3/16384.
- Outputs: `replays/sixp/replay-stdout.json` and `replays/sixp/replay_followup-stdout.txt`.

### 4.2 Independent recomputation

`scripts/g3a3_independent_check.py` uses fractions and sympy, imports nothing from `six-particle-check/`, and runs in 8.5 s. Receipt: `receipts/g3a3-receipt-device.json`. All checks below pass.

| Check | Result |
|---|---|
| **K** Kinematics | Σλλ̃ = 0; ⟨12⟩ = 9, [34] = 15, h = 332150625. All 15 pair and 20 triple masses nonzero; the stated lists are reproduced. A = 471342240, T = 1229373936, O₁ = 525096513/2, O₂ = −286689456 = 6·Haf, Haf = −47781576. All momenta lie on a three-plane (λ̃ ∝ λ). |
| **P1** | 2A − T = 6·Haf(s) holds as a polynomial identity in general massless six-point kinematics. Proof: a homogeneous cubic in the 9 free invariants that vanishes on the 165-point principal lattice \|x\| = 3 is zero. |
| **P2** | Σ over 60 unoriented hexagons of ∫_{Δ₅} X_σ³ = (3A+T)/60480 = O₁/6048 − O₂/967680, also as a general polynomial identity. It equals 6118983/140 at the fixture. This is a third method, by brute-force Dirichlet integration, beside the report's two. |
| **P3, P4** | With p₅ = p₆ = 0 the hexagon sum reduces to stu/2016, and the three boxes sum to stu/2016. So 12·2016·M → 12 stu = a·3stu with a = 4 = x(x+1)/3 at x = 3: the loop-side factor 12 = ⟨(q₆²)²⟩t² agrees with the soft-theorem descendant. |
| **C** Calibrations | Virasoro–Shapiro: 2ζ(3)stu and 2ζ(3)²(stu)². Amplitude units = 3 × E₍₀,₁₎. This gives c₁ = 4ζ(2)ζ(3)/4⁶, c₂ = 24ζ(2)²/(5·4⁶) = π⁴/30720 = (3/10)(π²/96)², and c₃ = 4ζ(6)/(9·4⁶) = π⁶/8709120. All five circle-table entries and the invariant ratios 3/10, 1/30, 1/630 hold. KK box: κ²/(2πR(4π)⁵) = π²ℓ_P⁹/(16R); U₆ = ζ(3)ℓ_P⁹/(32R³) and U₁₂ = π⁶ℓ_P⁹R³stu/8709120. 2Γ(−1+ε)ζ(−2+2ε) → ζ(3)/π² (checked numerically to 60 digits; the only numerical check). |
| **G** Green–Wen | From eqs. (3.28)–(3.30) as printed (`lit/Green-Wen-1904.13394v2.pdf`, SHA-256 `eb6988f5…40`): (3.28) = 2D E₍₀,₁₎, the τ₂³ terms cancel, and lowering by (x−2)/2 gives exactly (3.33): d₁ = ζ(2)ζ(3), d₂ = −4ζ(2)²/15 = −π⁴/135, d₃ = ζ(6)/15 = π⁶/14175, so d₃/d₂ = −π²/105. |
| **E** Reads | D = b + 5a/32 kills T. B₂ follows from D = 1 (the released 3/10 row) and also from the NMHV-singlet sewing route (λ²/c moved from 2 to 10/3, times 2/63). The stated row identity gives D_P₂ = 193/192 and D_P₃ = 75/128, and the genus-zero sphere (D = 2). The four reads, both residuals and 105(B₃−P₃) + π²(B₂−P₂) = 0 are reproduced exactly. With residuals K·d_g·hO₂ the combination vanishes for every K. |
| **R** Row algebra | Using the rows as printed in FOLLOWUP §2: the dual certificate (11/2, −29/6, 11/4, −23, 1/2, 9/4, −128) reproduces the ZZ row, so D_Z = 5/8 − g/3 − 128m₃₅. The S,S row equals 5/16·MHV + 13/48·70_S + 31/96·70_Z + 1/8·ZZ plus primitive rows. b_Z(0, 1, 2) = 0, 3/16, −1/24 from m₃₅ = 0, and b_Z(1) = 3/16 also from D_X = 1/6. N = c₁b_Z(1)/d₁ = c₂b_Z(2)/d₂ = 3/16384. |
| **F** Selection rule | Occupations are 4 for left flavours and 2 for right ones. On all 25 channels (15 pair, 10 triple) no internal state among 256 gives allowed sub-amplitude occupations (3-point uniform 1 or 2; 4-point uniform 2; 5-point in {2, 3}). Every massless residue of the selected component vanishes. |

### 4.3 Assessment of the specific points

- **Well-posedness and cancellation of the unknown normalization.** If both lower matches hold, B_g − P_g is the soft-null contact K·d_g·hO₂, with one genus-independent K = c₁^GW × (vertex conversion) × (1/8). This requires that all genus-g reads use one stripping (y^{3−2g} and a common dimensionful factor). The combination then vanishes identically in K (check E). The fixture lies on a three-plane, so the test sees only the O₂ direction of the contact. This is enough for a falsification test, and it is why the result is a statement "on this state".
- **IIA/IIB.** At fixed genus and fixed loop momenta the two theories differ only in the chirality-odd (ε₁₀) part of one chiral block. Each chiral block is a scalar in the vectors available to it: 4 directions from the external four-plane plus g loop momenta, at most 7 < 10 for g ≤ 3. So each ε-term vanishes before loop integration, and the amplitudes coincide on this state through genus three. The argument is sound. It relies on fixed-loop-momentum chiral splitting through genus three (2203.09099, hep-th/0501196), which I accepted as a literature input.
- **Four-point calibrations.** Verified (check C).
- **25 factorization channels.** Verified as a selection rule (check F). Note that these are *vanishing-residue* checks: the selected component has no massless poles. They are not nontrivial residue matches, and the paper's wording should say so (C17).
- **Not independently rederived** (replayed only, or accepted as argued):
  - the Spin(7)-invariant eight-form rows and the plethysm (`normal_forms.py`, `controls.py`);
  - the five-point soft and KLT reconstruction of F_MHV = 14O₁ − 3O₂/16;
  - the hexagon numerator reduction to (e_z·q)²t₈(F⁴);
  - the scalar soft exponents (I checked the consistency Y⁴V², Y³V³ with the string Y^{6−g}V^g);
  - Green–Wen's assumption that E^{(3)}₂,₂ obeys a first-order equation (their §3.2, item 1, justified in their §6);
  - the analytic modular-graph inputs (D₃ = E₃ + ζ(3); ∫E₃ = 0; no D⁶R⁴-order threshold in 10D at genus one).

### 4.4 G3a.4: follow-up normalization

- **b_Z = 3/16 by two methods.** These are independent string inputs: the torus Koba–Nielsen value D_X = 1/6, and the representation-theoretic zero m₃₅ = 0. They share the IIB Ward-row machinery; both row equations are reproduced.
- **Genus two.** No invariant three-form exists in Λ³(ℝ²⊕ℝ⁵) under SO(5), so m₃₅ = 0 holds through genus two.
  - This gives b_Z(2) = −1/24, and then D_S(IIB, g=2) = 193/192 − 1/192 = 1 = D_B₂. **The genus-two identification is thus confirmed on this state directly, without d₂ or the Green–Wen ratio.**
  - The same formula gives b_Z(0) = 0, in agreement with Green–Wen's d₀ = 0, and reproduces their d₁:d₂ ratio through N. That is a nontrivial agreement between the worldsheet zero and their modular equation.
- **Genus three.** m₃₅ = 0 is not available (three normals can form a three-form; it would give b_Z(3) = −11/16, whereas 9/80 is required). The genus-three identification therefore follows only from the pass, the genus-two confirmation and the Green–Wen modular relation.
- **Independence of 3/16384·d_g from eleven-dimensional inputs.** Confirmed. N = c₁b_Z(1)/d₁ uses the string genus-one D⁶R⁴ coefficient, the torus measurement and Green–Wen. The genus-two check uses the DGPR period c₂ = 24ζ(2)²/(5·4⁶), which equals the eleven-dimensional (3/10)λ² numerically but is computed on the string side. Neither the released 3/10 row nor the circle amplitude enters. What N shares with P_g is the Ward-row framework and the unit conventions (h, c_g).

### 4.5 G3a.5: interpretation

Paper 3 states correctly what the six-particle check does not test: the compact quantum-source comparison, the regulated source and measure identification, the ambient lift, and evidence for cancellation. The intro, logical map and falsification list are consistent with that. Three additions are needed:

- (i) After the follow-up, both lower identifications are **confirmed on this state**: genus two directly, genus three through the Green–Wen relation (C14, C16, C18).
- (ii) The test concerns one six-particle component (the O₂ direction on three-plane kinematics). It does **not** establish that the closed sextic differences H⁽²⁾, H⁽³⁾ vanish, which item 2 of Prediction 8.6 assumes (C18).
- (iii) The strategy audit's P6 gap for the actual class is unaffected (C18).

Precision fixes: "3/16384" should read "3/16384·d_g for a unit pure-ZZ vertex hO₂" (C15); the 25 channels are vanishing-residue checks (C17); the status labels need updating (C3, C14, C19).

## 5. Proposed text corrections (Old/New)

All Old strings occur verbatim in the 17:41Z snapshot (`scripts/check_old_strings.py`, output `receipts/check_old_strings.txt`). C9 overlaps G2's correction of the same sentence and already includes it.

### Paper 3 (`work/paper3/src/`)

**C1** `sec-intro.tex`, §1.2 item 3

Old:
```
the normalization of the scalar form of the condition (conditional on an undecided classical condition \(\chi_9=0\))
```
New:
```
the normalization of the scalar form of the condition (its constants are unconditional in the stated conventions; using it as a necessary condition requires the undecided classical condition \(\chi_9=0\))
```

**C2** `sec-intro.tex`, status table row 5

Old:
```
& released as derived; normalization recomputed by track B (B2) &
```
New:
```
& implication released as derived; constants recomputed by track B (B2) and independently audited (G3a.1, verdict (b)) &
```

**C3** `sec-intro.tex`, status table row 27

Old:
```
Six-particle falsification test of two lower identifications passed; normalization \(3/16384\) & \ref{sec:sixparticle} & single fresh agent, replayed on the device; unaudited &
```
New:
```
Six-particle falsification test of two lower identifications passed; both identifications confirmed on this state by an independent normalization \(3/16384\cdot d_g\) & \ref{sec:sixparticle} & single fresh agent, replayed on the device; independently audited (G3a.3--G3a.4, verdict (b)) &
```

**C4** `sec-intro.tex`, §1.2 item 7

Old:
```
One cheap falsification test of that chain has been passed.
```
New:
```
One cheap falsification test of that chain has been passed, and its remaining normalization was confirmed by an independent string computation; this concerns only the two lower amplitude identifications on one six-particle state.
```

**C5** `sec-classical.tex`, Prop. 4.4 status and conventions

Old:
```
\stD\ In the explicit Clifford, cubic and edge conventions of Gate A2,
```
New:
```
\stD\ (the conditional implication) \stAud{G3a.1, verdict (b), for the constants} In the explicit Clifford, cubic, edge and charge-volume orientation conventions of Gate A2,
```

**C6** `sec-classical.tex`, Prop. 4.4: make the M-theory matching of b explicit

Old:
```
Conditional on \(\chi_9=0\) (\S\ref{sec:chi9}), cancellation requires the restored ten-point read of the anomaly to equal
```
New:
```
Conditional on \(\chi_9=0\) (\S\ref{sec:chi9}), and with \(b\) matched to the M-theory four-graviton coefficient \(\pi^2\lP^6/96\) (Appendix~\ref{app:conventions}), cancellation requires the restored ten-point read of the anomaly to equal
```

**C7** `sec-classical.tex`, after Prop. 4.4: name the routes and the literature

Old:
```
with independent coupling routes through \cite{ChesterPufuYin2018} and a second published normalization.
```
New:
```
with independent coupling routes through \cite{ChesterPufuYin2018} and Grimm--Pugh--Weissenbacher (arXiv:1412.5073). The four-graviton coefficient \(\pi^2\lP^6/96=\ell_{11}^6/384\) is the eleven-dimensional lift of the type IIA one-loop \(R^4\) term \cite{GreenGutperleVanhove1997,RussoTseytlin1997}; the implied coefficient of \(C\wedge X_8\) agrees in sign and size with the membrane-tension normalization of Haupt--Lukas--Stelle (arXiv:0810.2685); and the \(D^6R^4\) coefficient of \cite{ChesterPufuYin2018} is \(3/10\) of its square, the released calibration. The independent audit G3a.1 rederived all of these numbers and replayed both normalization computations.
```

**C8** `sec-classical.tex`, Prop. 4.4: unit h₂

Old:
```
In units of the finite Einstein-relative two-loop residue prefactor \(h_2=\pi^6\lP^{18}/71165952000\) the target is \(Q=q_2/h_2=160875\,\Lambda(P_{\rm unit})\).
```
New:
```
In units of \(h_2=\pi^6\lP^{18}/71165952000\), the Einstein-relative prefactor of the two-loop four-graviton pole of \cite{Bern} (\(\epsilon\) times the pole coefficient, with the four-point tree coupling removed; used only as a unit, not as a claim that the anomaly is this pole), the target is \(Q=q_2/h_2=160875\,\Lambda(P_{\rm unit})\).
```

**C9** `sec-classical.tex`, §4.4 (includes the G2 parenthesis)

Old:
```
Two subsequent analyses (CHI9, CHI9-SEVEN) reduced the question to explicit polynomial Ward/BV lifting problems. The first global fallback, the seven-field system \(J_7u+U_7h=a_7\), has at most 2,234 coordinates and at most 1,472 conditions; it remains undecided because the archived regular Ward primitive was not serialized.
```
New:
```
Gate A2 itself reduced \(\chi_9\) to a finite rank comparison, \(\operatorname{rank}M_9=\operatorname{rank}[M_9\mid o_9]\), whose matrices have not been assembled. CHI9 reduced the weaker, proof-relative condition \(\chi_9^{\rm restr}\) actually used by the ten-point scalar row (implied by \(\chi_9=0\)) to specified, not yet assembled, polynomial Ward/BV lifting problems, and CHI9-SEVEN attacked the first of them. This first global fallback, the seven-field system \(J_7u+U_7h=a_7\), is one sufficient route, not equivalent to \(\chi_9^{\rm restr}=0\); under the archived Gram-extension hypotheses it has at most 2,234 coordinates and at most 1,472 conditions (the consistency question of NOTE-B-0005-9, \S\ref{sec:sevenbounds}, concerns the same target). It remains undecided: the archived certificates prove existence of the needed regular Ward primitive but do not serialize it, and an eight-hour reconstruction did not complete it.
```

**C10** `sec-classical.tex`, §4.4

Old:
```
\stOpen\ \(\chi_9\) matters only for the scalar comparison of Proposition~\ref{prop:gateA2}; neither the class equation nor the detector of \S\ref{sec:detector} depends on it.
```
New:
```
\stOpen\ \(\chi_9\) matters only for the scalar comparison of Proposition~\ref{prop:gateA2}, which strictly needs only \(\chi_9^{\rm restr}=0\), or can be replaced by Gate A2's affine-fiber test on the sum \(\A+b^3O\). Neither the class equation, nor the exclusion test of Lemma~\ref{lem:finitejet}, nor the detector of \S\ref{sec:detector} depends on it. (The ``detector'' named in CHI9 and in the released item \texttt{open-chi9} is the Gate A2 ten-point scalar row, not the detector of \S\ref{sec:detector}.)
```

**C11** `sec-conditional.tex`, §8.3: dangling sentence

The sentence ends with a colon and no list follows; this is visible in the PDF on p. 28.

Old:
```
The required radius-independent coefficient \(\lP^{18}R^0\) occurs at genus three. With the common Einstein residue divided out, the four-graviton coefficients are:
```
New:
```
The required radius-independent coefficient \(\lP^{18}R^0\) occurs at genus three.
```

**C12** `sec-conditional.tex`, §8.5 status tag

Old:
```
\stL\ (a fresh agent with offline replay verified on the device; not audited)
```
New:
```
\stAud{G3a.3--G3a.4, verdict (b)} (produced by a single fresh agent; offline replay verified on the device and by the auditor)
```

**C13** `sec-conditional.tex`, §8.5: premises of the combination

Old:
```
Since \(d_3/d_2=-\pi^2/105\) there, the two proposed lower matches imply \(105(B_3-P_3)+\pi^2(B_2-P_2)=0\), independently of the unknown IIB normalization.
```
New:
```
Since \(d_3/d_2=-\pi^2/105\) there (the weak-coupling expansion (3.33) of the modular form \(\mathcal E^{(3)}_{2,2}\) of \cite{GreenWen2019}, which rests on their first-order equation (3.30)), and since the IIA and IIB amplitudes coincide on this NS--NS state through genus three (all external vectors lie in a four-plane, so the chirality-odd parts of the chiral blocks vanish at fixed loop momenta), the two proposed lower matches imply \(105(B_3-P_3)+\pi^2(B_2-P_2)=0\), independently of the unknown IIB normalization.
```

**C14** `sec-conditional.tex`, Computation 8.7, last sentence

Old:
```
and a genus-two worldsheet check gave the same absolute value.
```
New:
```
and a genus-two worldsheet check gave the same absolute value. At genus two this check reproduces \(B_2\) directly, without the modular ratio \(d_3/d_2\); the genus-three identification follows from the pass together with that ratio.
```

**C15** `sec-conditional.tex`, Computation 8.7

Old:
```
The common remaining IIB contact normalization is \(3/16384\) in the unit \(ZZ\) convention.
```
New:
```
The common remaining IIB contact normalization is \(3/16384\cdot d_g\) for a unit pure-\(ZZ\) vertex \(hO_2\), with \(h=\langle12\rangle^4[34]^4\) and \(O_2=2\sum s_{ij}^3-\sum s_{ijk}^3\) (equivalently \(3/131072\cdot d_g\) on the NS--NS state).
```

**C16** `sec-conditional.tex`, §8.5 (scope of the arithmetic recheck)

Old:
```
We rechecked the arithmetic of the differences and of the vanishing combination.
```
New:
```
We rechecked the arithmetic of the differences and of the vanishing combination. The independent audit G3a recomputed the kinematics, the hexagon moment, the four-point calibrations, the ratio \(d_3/d_2\) from \cite{GreenWen2019} and the channel selection rule, and replayed the Ward-row solves.
```

**C17** `sec-conditional.tex`, §8.5 (nature of the 25 channel checks)

Old:
```
The checks include 25 factorization channels, soft limits, a second gauge, and an independent classical sewing recovering \(3/10\) (\ev{work/six-particle-check/}).
```
New:
```
The checks include the vanishing of every massless residue of the selected component on all 25 channels (15 two-particle and 10 three-particle; a flavour-occupation selection rule, checked by an explicit sum over the 256 internal states of each channel), soft limits, a second gauge, and an independent classical sewing recovering \(3/10\) (\ev{work/six-particle-check/}).
```

**C18** `sec-conditional.tex`, §8.5 "What the pass means"

Old:
```
\paragraph{What the pass means.} A necessary condition on the two lower (genus-two and genus-three) identifications of the circle chain has been tested, and could have failed. It does not test the compact quantum-source comparison, the regulated source and measure identification, or the ambient lift, and it is not evidence for eleven-dimensional cancellation.
```
New:
```
\paragraph{What the pass means.} A necessary condition on the two lower (genus-two and genus-three) identifications of the circle chain has been tested, and could have failed. With the follow-up normalization both identifications are confirmed on this one state: the genus-two one directly, the genus-three one through the modular relation of \cite{GreenWen2019}. This concerns one six-particle component on three-plane kinematics; it does not establish the vanishing of the closed sextic differences \(H^{(2)},H^{(3)}\) assumed in item~2 of Prediction~\ref{pred:circle}. It does not test the compact quantum-source comparison, the regulated source and measure identification, or the ambient lift, so the gap identified by the strategy audit (P6) is unaffected, and it is not evidence for eleven-dimensional cancellation.
```

**C19** `app-audits.tex`, "Other checks", six-particle bullet

Old:
```
the offline replay was reproduced on the project computer. These are single-agent results.
```
New:
```
the offline replay was reproduced on the project computer. Both were audited independently in audit group G3a (\ev{work/audit-paper3-g3a/AUDIT-paper3-g3a.md}): verdict (b), verified with corrections.
```

**C20** `app-audits.tex`, "Cross-track confirmations"

Old:
```
Track B independently recomputed the Gate~A2 normalization (B2) and the
```
New:
```
Track B independently recomputed the Gate~A2 normalization (B2; both audited in G3a.1) and the
```

**C21** `app-conventions.tex`, R⁴ coefficient row

Old:
```
Four-graviton \(R^4\) coefficient & \(\pi^2\lP^6/96\) (Einstein-normalized, common units); \(\lambda=\pi^2/96\)\\
```
New:
```
Four-graviton \(R^4\) coefficient & \(\pi^2\lP^6/96=\ell_{11}^6/384\) (Einstein-normalized, common units) \cite{ChesterPufuYin2018}, the lift of the IIA one-loop \(R^4\) term \cite{GreenGutperleVanhove1997,RussoTseytlin1997}; \(\lambda=\pi^2/96\)\\
```

**C22** `app-conventions.tex`, two-loop pole row (nit)

Old:
```
coordinates \((219/2,1261)\) on \((\sigma_2^3,\sigma_3^2)\)
```
New:
```
coordinates \((219/2,1261)\) on \((\sigma_2^3,(stu)^2)\), \(\sigma_2=s^2+t^2+u^2\)
```

**C23** `app-conventions.tex`, six-particle units row

Old:
```
\(d_2=-\pi^4/135\), \(d_3=\pi^6/14175\)\\
```
New:
```
\(d_2=-\pi^4/135\), \(d_3=\pi^6/14175\) (\cite{GreenWen2019}, eq.~(3.33)); remaining contact \(3/16384\cdot d_g\) per unit \(ZZ\) vertex \(hO_2\)\\
```

**C24** `app-evidence.tex`, replay columns

Old:
```
& \ev{I8/2-evidence/two-loop/gateA/REPLAY-GATE-A2.py}\\
```
New:
```
& \ev{I8/2-evidence/two-loop/gateA/REPLAY-GATE-A2.py}; \ev{loop/two-loop-B/work/replay_B2.py}; audit: \ev{work/audit-paper3-g3a/scripts/g3a1_normalization_check.py}\\
```

**C25** `app-evidence.tex`, six-particle replay column

Old:
```
& \ev{replay.py}, \ev{replay_followup.py}\\
```
New:
```
& \ev{replay.py}, \ev{replay_followup.py}; audit: \ev{work/audit-paper3-g3a/scripts/g3a3_independent_check.py}\\
```

### Proposed claim additions (`work/paper3/CLAIMS-additions.yaml`)

**Y1** `T2-normalization`: amend the statement; status, audits and dependency follow below.

Old:
```
statement: "Gate A2 constants μ = −2 (t₀=1, λ/κ=1/2, σ=1/2, g₀=−1/8, ξ=2); 442368 = 96³/2; in loop units h₂ = π⁶ℓ_P¹⁸/71165952000 the target is Q = 160875·Λ(P_unit) (negative; 38, 454, 50582 mod 1009, 1013, 65537)."
```
New:
```
statement: "In the Gate A2 conventions (explicit Clifford, cubic and edge conventions; charge-volume orientation N_vol; unit quintic P_unit; Einstein-relative four-graviton amplitude): μ = Λ(P_amp)/Λ(P_unit) = −2 (t₀=1, λ/κ=1/2, σ=1/2, g₀=−1/8, ξ=2). With the M-theory R⁴ coefficient α = ℓ₁₁⁶/384 = π²ℓ_P⁶/96 (CPY 1804.00949, the lift of the IIA one-loop term, hep-th/9706175, hep-th/9707134; cross-checked with 1412.5073 and the membrane-tension normalization of C∧I₈, 0810.2685), the classical target is q₂ = π⁶ℓ_P¹⁸Λ(P_unit)/442368, 442368 = 96³/2. In units of the BDDPR pole prefactor h₂ = π⁶ℓ_P¹⁸/71165952000 (hep-th/9802162), Q = 160875·Λ(P_unit) (negative; 38, 454, 50582 mod 1009, 1013, 65537). The constants are unconditional; their use as a necessary condition is T2-cancellation-condition."
```
In the same block: `status: verified` becomes `status: audited`; `audits: []` becomes `audits: ["ws:work/audit-paper3-g3a/AUDIT-paper3-g3a.md (G3a.1, verdict b)"]`; `depends_on: [T2-cancellation-condition]` becomes `depends_on: [O3-theorem-I, O2-coefficient]`; and add `two-loop/gateA/REPLAY-GATE-A2.py` and `"ws:loop/two-loop-B/work/replay_B2.py"` to `evidence`.

**Y2** `T2-six-particle-check`: status and inputs.

Old:
```
note: "Single fresh agent; offline replay reproduced on the project computer. Tests only the two lower (genus 2/3) identifications of T2-circle-iia-chain; not evidence for cancellation."
```
New:
```
note: "Single fresh agent; offline replay reproduced on the project computer; audited in G3a (verdict b). Imported inputs: Green–Wen's first-order equation for E^{(3)}_{2,2} (1904.13394 §3.2, (3.30)–(3.33)); fixed-loop-momentum chiral splitting through genus three (IIA = IIB on the state); string four-point coefficients (Virasoro–Shapiro, 1405.6226, 1308.6567); the released 3/10 row; analytic modular-graph identities. Spin(7)/SU(8) row construction replayed, not independently rebuilt. Confirms the two lower (genus 2/3) identifications of T2-circle-iia-chain on one six-particle NS–NS state (genus two directly, genus three via the Green–Wen ratio); does not establish H⁽²⁾ = H⁽³⁾ = 0 as classes, the compact quantum-source comparison or the ambient lift; not evidence for cancellation."
```
In the same block: `status: proved` becomes `status: audited`; `audits: []` becomes `audits: ["ws:work/audit-paper3-g3a/AUDIT-paper3-g3a.md (G3a.3–G3a.4, verdict b)"]`.

**Y3** `amend_existing` → `T2-cancellation-condition`

Old:
```
proposed_note: "Normalization independently rebuilt by track B (see T2-normalization). The class-level form (T2-class-equation) and the χ₉-independent detector (T2-nine-plane-detector) supersede the need for χ₉ in exclusion arguments; χ₉ remains needed for the scalar form."
```
New:
```
proposed_note: "Normalization independently rebuilt by track B and audited (see T2-normalization; G3a.1). The class-level form (T2-class-equation), the finite-jet exclusion (T2-finite-jet) and the χ₉-independent detector (T2-nine-plane-detector) supersede the need for χ₉ in exclusion arguments; the scalar form needs χ₉ = 0, or only the proof-relative χ₉^restr = 0 of CHI9, or Gate A2's affine-fiber test on the sum. The numerical target assumes b matched to the M-theory R⁴ coefficient. Proposed: depends_on += [T2-normalization]."
```

### Public `I8/2-evidence/CLAIMS.yaml` (next release; nothing here is an error)

**P1** `open-chi9`: scope qualifiers.

Old:
```
the seven-field system J₇u + U₇h = a₇ (at most 2,234 coordinates, at most 1,472 conditions) remains undecided because the archived regular Ward primitive is not serialized. Needed only if the two-loop anomaly class is nonzero.
```
New:
```
the seven-field system J₇u + U₇h = a₇, one sufficient route (under the archived Gram-extension hypotheses at most 2,234 coordinates and at most 1,472 conditions), remains undecided because the archived regular Ward primitive is not serialized. Needed only for the scalar form of T2-cancellation-condition (the restricted condition suffices there), and only if the two-loop anomaly class is nonzero; class-level exclusion tests do not need it.
```

**P2** `T2-cancellation-condition`: when this audit is released, add it to `audits` (currently `[]`). Optionally add after "μ = −2" the phrase "and the R⁴ coefficient matched to M-theory (π²ℓ_P⁶/96 in the Einstein-relative amplitude)".

**R1–R2** (§3.1): re-record `two-loop/gateA/A2-MANIFEST.json` and the receipt hashes, or annotate them as pre-redaction values; make the `PUBLIC` path in `REPLAY-GATE-A2.py` relative to the script.

## 6. Replay instructions

All commands run from `I8-workspace/work/audit-paper3-g3a/`. Python 3.10+ with sympy 1.14 and mpmath (tested: Python 3.10.12, sympy 1.14.0, on the project computer's Linux shell). Assertions must be enabled (no `-O`). Every replay works on copies.

```
python3 -B -I scripts/g3a1_normalization_check.py --out receipts/g3a1-receipt-device-rerun.json   # N1–N12, ~3 s
python3 -B -I scripts/g3a3_independent_check.py --out receipts/g3a3-receipt-device.json           # K,P,C,G,E,R,F, ~9 s
python3 -B -I scripts/g3a_misc_checks.py "$PWD" --out receipts/g3a-misc-receipt-device.json       # M1–M4
python3 -B scripts/check_old_strings.py > receipts/check_old_strings.txt                         # Old strings vs 17:41Z snapshot
# Gate A2 replay (copy; PUBLIC path patched, see diff against the copied original in the same folder):
(cd replays/gateA2 && python3 -B -X utf8 REPLAY-GATE-A2.audit-copy.py)                         # ~5 s
# Track-B replay (copy; PUBLIC path patched; shim adds hashlib.file_digest for Python 3.10):
(cd replays/B2/track/work && python3 -B run_B2_py310_shim.py)                                   # PASS line, ~5 s
# CHI9 replay (copy; output must equal the released EXACT-RECEIPT.json):
(cd replays/chi9 && python3 -B -X utf8 REPLAY-CHI9.py --output "$PWD/replay-chi9-audit.json" && cmp replay-chi9-audit.json EXACT-RECEIPT.json)
# Six-particle replays (mirrored copy so that pinned relative paths resolve):
(cd replays/sixp/ws/work/six-particle-check && python3 -B replay.py && python3 -B replay_followup.py --verify-receipt)
```

## 7. Input hashes and provenance

- **Paper snapshot (17:41Z)**: `inputs/SNAPSHOT-20261119T1741Z-SHA256.txt`; the files are in `inputs/paper3-snapshot-20261119T1741Z/{src,root}/`. Key hashes: `main.pdf` `2dbeea6097e870c5…f1`, `main.tex` `f39134ea…73`, `sec-classical.tex` `6547290f…0a`, `sec-conditional.tex` `593c2085…5a`, `sec-intro.tex` `bce42ce3…a3`, `app-audits.tex` `70c50999…58`, `app-conventions.tex` `e5dd9559…49`, `app-evidence.tex` `48b19471…9b`, `CLAIMS-additions.yaml` `7f2f9275…58`. All are identical to the 16:31Z snapshot (`inputs/SNAPSHOT-SHA256.txt`).
- **All other inputs read** (public release, loop B2, CHI9/CHI9-SEVEN, six-particle and follow-up, Green–Wen PDF, G2 audit, controller queue): full SHA-256 in `inputs/AUDIT-INPUT-HASHES.txt`. Key values:

| Input | SHA-256 (prefix) |
|---|---|
| `I8/2-evidence/CLAIMS.yaml` | `9ba01d1968ef7647` |
| `GATE-A2.md` | `153863c887aa50c0` |
| `REPLAY-GATE-A2.py` | `9bc3d25215d01d60` |
| `A2-EXACT-RECEIPT.json` | `7bedbf04e68fb5b6` |
| `certificates.zip` | `a66f69e48ab9fe05` |
| `TWO-LOOP-STAGE1.md` | `72a77ed563115844` |
| `CHI9.md` | `4382c8b951c34f66` |
| `CHI9-SEVEN.md` | `1e036f7318545a71` |
| `REPORT-B-0002.md` | `af55b3192219c751` |
| `replay_B2.py` | `2d3f2b87e072e8c4` |
| `B2-certificate.json` | `b8e4578aa925eba3` |
| `SIX-PARTICLE-CHECK.md` | `8b36ed807a221817` |
| `FOLLOWUP-NORMALIZATION.md` | `e9552b3aedf165ae` |
| `replay.py` | `dc03e42429cc6053` |
| `replay_followup.py` | `ba75f730b0aadfbd` |
| `exact-results.json` | `7588dc318b10bd2d` |
| `followup/result.json` | `53d298a86fde1ce7` |
| Green–Wen 1904.13394v2 PDF | `eb6988f536ddde3b` |

- **Auditor's scripts, receipts and replay outputs**: `receipts/MANIFEST-g3a.sha256`.
- **Literature** read directly. In this session: Green–Wen 1904.13394v2, §3.2, eqs. (3.23)–(3.33) (`lit/`, hash above). In the interrupted session (see its handoff): CPY 1804.00949v3, GPW 1412.5073v1, HLS 0810.2685, BDDPR hep-th/9802162 and GGV hep-th/9706175, at the equations cited in §2.

## 8. Limits of this audit

- **Not independently re-derived**:
  - the Spin(7)/SU(8) exterior-algebra rows and the plethysm of the six-particle reconstruction (replayed; the linear algebra on the stated rows was checked);
  - the five-point soft/KLT polynomial;
  - the hexagon numerator reduction;
  - the CHI9-SEVEN contact minors behind the lower bound 762 (private archive, python-flint unavailable on this device);
  - the archived angular-target counts behind 2,234.
- **Accepted as literature or analytic inputs**: Green–Wen's first-order equation for E^{(3)}₂,₂; fixed-loop-momentum chiral splitting through genus three; E₍₀,₁₎ perturbative coefficients; D₃ = E₃ + ζ(3) and ∫E₃ = 0; the absence of a genus-one D⁶R⁴ threshold in ten dimensions.
- **Not human-reviewed.** This is one AI auditor's report.
