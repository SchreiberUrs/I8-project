# REPORT — classical-sign audit (I8): the classical / input half of the sign of the cancellation target

Standby agent G1 (Opus) wrote this report. It took over the classical-sign audit after the first auditor's session stopped at its usage limit (about 11:22Z). Work ran on 26 November 2026, 13:28Z to about 13:58Z. The predecessor's `NOTES.md` (N1–N14) and `outbox/PLAN.md` are used, and credited where they are used. G1's own notes are `NOTES-G1.md` (G1-1 to G1-8).

**Labels.** *proved* / *checked* / *reported* / *forecast* / *heuristic* / *conditional* / *open*. "(G1)" means done by G1 in this session. "(pred.)" means done by the predecessor and not redone by G1. External M-theory or string inputs are labelled *external input*. They are never used as evidence. The argument "M-theory requires cancellation" is used nowhere. The S3 result (c ≡ 9/512) is used only in §1, to say what each sign of the target would mean. Nothing was tuned to it.

---

## 0. Verdict

| Quantity (for α > 0) | Verdict | Label |
|---|---|---|
| **sign of βκ** | **confirmed: βκ > 0** (two independent routes, §2 S1–S6) | checked against the sources; α itself is an external input |
| **sign of K₅·U** | **confirmed: sgn(K₅·U) = −1** for βκ > 0. This is a statement about the real coefficients of the Lorentzian action on the twisted components | proved (G1, on paper) and checked (G1 script; B's committed check, reported). Premise π0 is not checked |
| **sign of C** (classical β³ coefficient) | **confirmed as registered**: C is odd in βκ and enters only through sgn(K₅U) and βκ, both confirmed. C by itself is **not** convention-invariant: it flips together with the loop multiplier L under γ → −γ and under the overall sign of the action. Only sgn(C·L) = −sgn(c) is meaningful | proved (G1, parities); checked (G1 arithmetic of the classical multiplier); the values are reported |

**On the classical side nothing is reversed.** The chain from "α > 0 in CPY's conventions" to "sgn(K₅U) = −1 and the registered C" holds at every step that can be checked.

**Stated item N14: the physical weight.** This item is not on the classical side, and it is not settled. The ledger multiplies the formal two-loop constant 𝒯 by +ħ². Assume three things:

- **W1:** the physical weight is e^{iS_M/ħ}, with S_M the real Lorentzian action.
- **W2:** the package's couplings are the real coefficients of S_M.
- **W3:** 𝒯 is the constant of the formal weight e^{S/ħ_f}.

Then ħ_f = ∓iħ and ħ_f² = −ħ², and **the target changes sign**. This is *conditional* (derived by G1; it agrees with pred. N7 and N14). The ledger's real weight e^{S/(2κ²ħ)} is attributed to a "paper-3 weight". G1 found no such statement in the release's paper sources. The π0 agent's own file lists the identification of the physical loop measure as open. *(checked: search; reported)*

---

## 1. What this implies for the cancellation target

The ledger's scaling law is in `TWISTED-STATUS.md` §3.3 and `audit-units/AUDIT-units.md` §2: c = −K₅³/(ħ_f² 𝒯 G⁵ G_loop⁷ U w¹²). Write ħ_f for the loop parameter of the formal weight in which 𝒯 is defined. Two loop-side inputs are taken as reported:

- G_loop = −G (three determinations, §2.2 of TWISTED-STATUS);
- G¹²w¹² > 0 (real couplings; B's caveat).

With these inputs,

  **sgn(c_target) = sgn(K₅U) · ζ · sgn(𝒯),  ζ := sgn(ħ_f²/ħ_phys²)**   *(proved, elementary)*

The classical half is confirmed: sgn(K₅U) = −1 for βκ > 0, and βκ > 0 for α > 0. Hence

  **sgn(c_target) = −ζ · sgn(𝒯).**

| loop constant 𝒯 | phase ζ | c_target | reading of S3's residue +9/512 *(conditional on π0–π3, link term, CPY α)* |
|---|---|---|---|
| < 0 (ledger: (2πi)⁻¹⁰/243) | +1 (ledger as written: weight e^{S/ħ}, real ħ) | +9/512 | form and size of cancellation |
| < 0 | −1 (G1 under W1–W3) | −9/512 | N·A = −c_target N·P: the anomaly adds to the obstruction ("doubling") |
| > 0 | +1 | −9/512 | doubling |
| > 0 | −1 | +9/512 | cancellation |

**Heuristic link between the two unknowns.** In the current 𝒯 the minus sign is exactly the i⁻¹⁰ in (2πi)⁻¹⁰. Under W1–W3, ζ = −1 is exactly the i² in ħ_f = ∓iħ. Per loop, ħ_f·(2πi)⁻⁵ = (−iħ)(−i)/(2π)⁵ = −ħ/(2π)⁵ is real, and at two loops ħ_f²(2πi)⁻¹⁰ = +ħ²/(2π)¹⁰. If no other ingredient of the package carries an odd power of i, then ζ·sgn(𝒯) = +1 and c_target = −9/512. Candidates for such an ingredient are the Witt-frame pairing, the chart sign and the −iB spinor bilinear of Gate A2 §5. *(heuristic; this is the loop side, and other agents are examining it; G1 does not settle it)*

---

## 2. The chain of signs, step by step

| # | Step | Result | Source | Label |
|---|---|---|---|---|
| S0 | sign and value of α | α = ℓ₁₁⁶/384 > 0: f_R4 = +stu/(3·2⁷) in A = f·A_SG,tree; 2κ² = (2π)⁵ℓ₁₁⁹ | CPY 1804.00949 (1.1)–(1.3), fn. 9, re-read (G1). (C.15) has s = (p₃+p₄)² = −⟨34⟩[34], the mostly-minus spinor convention, in which s > 0 in the physical channel | **external input**; reported (G1 re-read); the s > 0 reading is heuristic |
| S0′ | cross-check of α | (2π²/3)ℓ_P⁶/64 = ℓ₁₁⁶/384 from the IIA one-loop R⁴ term | GGV hep-th/9706175; RT hep-th/9707134; script `s4_I8_vs_X8.py` | checked (pred.; replayed by G1); the literature value is reported |
| S1 | amplitude coefficient → action coefficient | a (coefficient of t₈t₈R⁴ after stripping 1/2κ²) = α/192 > 0 | Tseytlin hep-th/0005072 (3.2)–(3.4); GPW (2.2) | checked arithmetic (pred. N2, N11); formulas reported |
| S2 | R⁴ and C∧X₈ in one superinvariant | GPW (2.4): (1/2κ²)∫[(t₈t₈ − ε₁₁ε₁₁/24)R⁴ − 3²2¹³ C∧X₈]·α²; X₈ = (1/192)(TrR⁴ − ¼(TrR²)²) (2.7). So λ/κ = 1/2 > 0 | GPW 1412.5073, re-read (G1); Gate A2 §7 eq. (15) | reported (G1 re-read; signs as Gate A2 states) |
| S3 | **relative sign of C∧G∧G and C∧X₈** | same sign: GPW (2.1) −(1/6)C∧G∧G with (2.4) −3²2¹³C∧X₈. Same as Bilal–Metzger, Tseytlin, Haack–Louis. Opposite sign in Duff–Liu–Minasian and Becker–Becker | GPW (G1 re-read); others (pred. N3) | reported; the literature is split (pred.) |
| S3′ | physical anchor for S3 | C equation of motion: d*G = −½G∧G − 2κ²T₂X₈ (G1 re-derived); ∫_{CY4}X₈ = −χ/24; primitive (2,2) flux is self-dual (Weil), so ∫G∧G > 0. Hence curvature charge and susy flux/M2 charge enter with opposite signs, as the tadpole ½∫G² + N = χ/24 requires. The DLM/BB sign would force both to the same side | G1-1; pred. N3, N10 | EOM: proved (G1). Tadpole reading: heuristic (the existence of brane-free susy flux vacua is reported) |
| S4 | X₈ versus I₈ | I₈ = (p₂ − p₁²/4)/48 = −P₈/(192(2π)⁴), with P₈ = trR⁴ − ¼(trR²)² (the release's "X₈"); I₈ = c₄/24 on CY4; real versus complex traces tr_R = 2tr_C | G1-1 (on paper); `s4_I8_vs_X8.py` | proved (G1); checked (replay) |
| S5 | orientation, C → −C | both topological terms flip together. With the literal γ = C, K₅ and U flip together, so K₅U is invariant. Orientation reversal flips both reads against the same volume, so K₅U is invariant again | — | proved (elementary; pred. and G1) |
| S6 | **package convention: +CFF/6, β·X₈, α = βκ/2** | release: classical terms R, −F∧*F/2, +C∧F∧F/6; X₈ = trR⁴ − ¼(trR²)²; β = π²ℓ_P⁶/48 = ℓ₁₁⁶/192 = 2α multiplies C∧X₈ (`app-conventions.tex`). Gate A2 §7: C → −C from GPW gives κ = +384a, λ = 192a, λ₀ = 1/2; §5: α = βλ/t₀, t₀ = 1 (§7 pole). So α = βκ/2. β multiplies the +P₈ (X₈-type) polynomial, not I₈ | release files read by G1; arithmetic (pred. N11, G1) | checked (G1: read and arithmetic) |
| ⇒ | **βκ > 0 for α > 0** | R1: S0 + S2 + S6. R2: S3/S3′ + S6, which gives βκ > 0 without using the sign of α. The two agree | — | **confirmed** (checked; the inputs are as labelled) |
| S7 | form of the Bianchi identity / G₇ | not used: the ledger uses action coefficients only | — | not checked; heuristic that it does not enter |
| S8 | twisting dictionary (literal restoration γ = C-component, μ = Beltrami metric) | U and K₅ are ratios of two reads of the same 11-form against the same volume. The orientation of ℂ⁵×ℝ and the volume normalisation therefore cancel in each | B-sign.json; G1-4 | proved (G1) for the cancellation; the restoration itself is premise π0 (open) |
| S9 | the quintic in holomorphic form | +κ(1/16)P₈∧C read on the literal fields = −(κ/2)·(B's c₅ = +γ∧c₄). The −8 comes from P₈ = 2trM⁴ − (trM²)² = −8e₄(M), traceless M. The 1/16 > 0 is (½)⁴ | G1-4 on paper; `G1_c4_identity.py` 60/60 with failing controls; B-sign.json; TWISTED-STATUS §2.1 (release unit quintic = +γ∧c₄, ratio −1/8 to γ∧(p₁²−4p₂), 40/40) | proved (G1); checked (G1); checked (B, reported) |
| S9′ | the CS term in holomorphic form | (1/6)C∧F∧F on three literal forms: all six orderings are equal by momentum conservation. U = +1 on B's J | G1-4 on paper | proved (G1) |
| S10 | phases | the couplings are real coefficients of S_M (Witt volume = real multiple of d¹¹x_M on the Lorentzian slice; G1-3). Phase of the weight: see N14 | G1-3 | the reality of the couplings is checked (G1, elementary, given Gate A2 §5); the weight is conditional (N14) |
| S11 | **sgn(K₅U) = −1 for βκ > 0** | K₅ = −½βκ on B's c₅ and U = +1 on B's J. The same sign holds in A's and π0's units (U = −1/8, K₅ = +βκ/4; U = +1/8, K₅ = −βκ/4) | G1-4, G1-8; sign-check/B-sign.json, COMPARISON.md | **confirmed**: proved and checked (G1); checked by three agents (reported) |
| S12 | **classical coefficient C** | odd under β → −β; flips with L under γ → −γ; C ∝ H and L ∝ 1/H under S → H·S. With π0's stripped couplings G1 obtains K₅³U⁴/(WG⁵) = +(βκ)³/4, i.e. +1/(2²⁸·27) per ħ²κ⁴/π¹⁰. That is AUDIT-units' magnitude, with π0's sign (opposite to A's −). A's trace-frame values: C = −1/55296, L = +1/972 | G1-6; AUDIT-units §3; COMPARISON-units | proved (parities, G1); checked (arithmetic, G1); values reported. N·P itself is not recomputed by G1 (reported: B, 262/262 rows) |
| S13 | assembly | sgn(c_target) = −ζ·sgn(𝒯) | §1 | proved (elementary); 𝒯 and ζ are open |

---

## 3. FOLLOWUP-001

**(1) The sign of α itself.** Three kinds of determination agree on α > 0. The common convention is mostly-plus, S = (1/2κ²)∫√−g[R + a(t₈t₈ − ε₁₁ε₁₁/24)R⁴ + …], a = α/192, which is equivalent to f_R4 = +stu ℓ₁₁⁶/384 with physical Mandelstams.

- (i) CPY: ABJM, from the c_T expansion and localization.
- (ii) GGV/RT: the 11d supergravity one-loop amplitude on T², matched to the type II one-loop term 2π²/3. It has the same sign as the tree-level ζ(3) term.
- (iii) Positivity/bootstrap bounds: Guerrieri–Penedones–Vieira (PRL 127 (2021) 081601) and Guerrieri–Murali–Penedones–Vieira (arXiv:2212.00151) exclude α < 0. This is reported from abstracts.

Label: *reported*. These are three independent kinds of argument, none recomputed beyond the arithmetic cross-check S0′ (pred. N12; G1 re-read CPY (1.1)–(1.3), fn. 9, (C.15)). **α > 0 is an external input.**

**(2) Kept separate.** The relative sign of C∧X₈ and C∧G∧G (S3) and the sign of α (S0) are different physical facts.

- Route R1 links them through supersymmetry (S2: λ/κ = 1/2 > 0).
- Route R2 fixes the CS/GS relative sign by inflow and the tadpole, independently of α.

The passage through the twist (S8–S11) carries no factor of i into the ledger's couplings. They are real coefficients of the Lorentzian action. The one sign it contributes is the c₄-versus-X₈ minus sign (S9). **The step that fixes sgn(βκ) for α > 0 is S6 together with S2 (or S3).** The twist then turns βκ > 0 into sgn(K₅U) = −1. The factors of i appear only in the weight (N14), not in the couplings.

---

## 4. N14 in detail (stated item; examined elsewhere too)

*Sources G1 used:*

- `twisted/pi0/outbox/CONVENTIONS-units.md`, the row "Loop parameter" and the last paragraph: "With weight exp(S_str/ℏ_str) …"; "With the paper-3 weight exp(S_str/(2κ₁₁²ℏ_phys)), … ℏ_str = 2κ₁₁²ℏ_phys"; "Absolute identification of the physical loop measure remains open".
- TWISTED-STATUS §3.3.
- AUDIT-units §1–§5.
- The release's paper sources (two-loop, order-three, order-two, overview). A search found no statement of the path-integral weight in them. *(checked: search)*

*Argument (derived, elementary; conditional on W1–W3 of §0):*

1. **W2 holds for the release's couplings.** On the Lorentzian slice, one Witt pair sits on (t, x₁) and four on spatial planes, so the Witt volume e¹f¹⋯e⁵f⁵e⁰ is a real multiple of d¹¹x_M. Also √(−det g) = 1 in the Witt basis. The release's reads (Einstein −1/2, +CFF/6, g₀ = −1/8) and B's literal reads are therefore real coefficients of S_M.
2. **The physical weight is e^{iS_M/ħ}** (W1; the sign of i does not matter).
3. Form integrals of the holomorphic densities do not change under continuation, so on twisted fields iS_M = −S_E is one holomorphic functional.
4. If 𝒯 belongs to the formal weight e^{S/ħ_f} (W3, as CONVENTIONS-units writes it), then ħ_f = ∓iħ.
5. Hence ħ_f^L Γ_L^formal = ħ^L Γ_L^phys, and at two loops Γ₂^phys = −Γ₂^formal.
6. The classical side is ∝ β³ ∝ +ħ²κ⁴, with real ħ from ℓ_P⁹ = 2ħκ²/(2π)⁸.
7. So the loop side of the class equation is −ħ²𝒯(…), not +ħ²𝒯(…).

Equivalently, this is an overall factor H = i on the action, and c ∝ H² (AUDIT-units §Summary 1).

*Relation to the predecessor.* Pred. N7 worked in a frame with real ħ and imaginary topological couplings, with an X₈-type quintic, and found K₅³/(Uħ²) < 0. The package's quintic +γ∧c₄ is −¼ times the X₈-type one, so in the package's polynomial N7 gives K₅³/(Uħ²) > 0. The ledger has K₅U < 0 with real ħ. N7 and N14 are therefore one statement: **the ledger contains the c₄-versus-X₈ minus sign but not the i² of the weight.** *(checked: G1 algebra)*

*What would remove the flip:*

- a demonstration that 𝒯 or ħ_str was calibrated against a physical e^{iS/ħ} quantity, rather than against a formal one-loop or contour normalisation; or
- a demonstration that the couplings are coefficients of −iS_M rather than S_M; or
- an odd power of i elsewhere in the package's loop normalisation.

None was found in the files G1 may read. *(open)*

*Answer to N14, as far as G1 can give it:* under W1–W3 the ledger's scaling law should read ħ_f² = −ħ² and c_target = −K₅³/(ħ²𝒯G¹²Uw¹²). With every other ledger entry unchanged, that is c_target = −9/512. *(conditional)* Whether W3 is true, i.e. how ħ was put into π0's 𝒯, is a loop-side question. G1 leaves it open.

---

## 5. What G1 re-derived, and what was taken over

- **Re-derived or recomputed by G1:**
  - the C equation of motion;
  - I₈ = −X₈ and I₈ = c₄/24 on CY4;
  - P₈ = −8e₄ on M ⊕ (−Mᵀ), with the multilinear form det(k_a·x_b) (on paper, plus the script `scripts/G1_c4_identity.py`, sha256 bb13ec59…0640: 60/60, controls fail);
  - U = +1 and K₅ = −½βκ on B's literal fields, including all ordering signs (G1-4);
  - the parities and the arithmetic of C (G1-6);
  - the assembly S13;
  - the N14 argument (G1-3).
- **Re-read by G1:** GATE-A2.md §5–§9, `app-conventions.tex`, sign-check/B-sign.json and COMPARISON.md, TWISTED-STATUS §1–§3 and Addendum 02, audit-units/COMPARISON-units.md and AUDIT-units.md (§1–§5 rows), GPW (2.1)–(2.7), CPY (1.1)–(1.3), fn. 9, (C.15).
- **Replayed:** the predecessor's `s4_I8_vs_X8.py` (sha256 a9c481a7…93a2): all eight identities give 0.
- **Not replayed:** B's `sign_check.py`. Its hash matches B-sign.json, but its input `c5.pkl` is absent from `strategy/agent-B/stages/`. G1's on-paper derivation and script cover its content.
- **Taken from the predecessor and not redone by G1:** the literature survey of S3 (BM Table 1, DLM, BB, Haack–Louis, Tseytlin) (N3); the Weil identity (N10); the positivity references (N12).

## 6. Not checked, or open

- **Premise π0** (the twisted J and c₅ are the restrictions of the physical terms), and the normalisation 1/16: reported from B and Gate A2.
- **The loop side:** G_loop = −G, sgn(𝒯), the anomaly orientation, the link term, the measure. All reported or open; not G1's task.
- **ζ** (N14): conditional as above.
- **S7** (the Bianchi identity): not checked; heuristic that it does not enter.
- The 1328-digit A and N·P: not recomputed.
- The magnitudes |b_tw| and 9/512: not rederived (reported: AUDIT-units, A).

## 7. Independence, files, budget

- **Not opened, by G1 or by the predecessor:** `work/orientation/`, `orientation-F/`, `calibration-F/`, `link-term/`. No list_triggers call. No helper agents.
- **Files read:**
  - the prompt `claude-outputs/PROMPT-classical-sign-opus.md`, this folder's PLAN, NOTES, STATE, FOLLOWUP-001 and HANDOVER-NOTE;
  - `twisted/shared/TWISTED-STATUS.md` and ADDENDUM-02, `twisted/shared/sign-check/` (B-sign.json, COMPARISON.md);
  - `audit-units/` (COMPARISON-units.md, AUDIT-units.md by grep);
  - `twisted/pi0/outbox/CONVENTIONS-units.md` (by grep; it is the ledger's cited source for ħ_str and 𝒯);
  - `strategy/agent-B/stages/sign_check.py` (header and imports);
  - the release (read only): `I8/2-evidence/two-loop/gateA/GATE-A2.md` §5–§9 and `I8/1-papers/src/*/` (conventions; searched).
- **Not read:** B's `RESPONSE-020.md`. The BF sign is a loop-side input here and is taken from TWISTED-STATUS §2.2/§3.4.
- **CPU:** about 1 CPU-minute in total (nice 19, one core). The predecessor used 0.02 CPU-h.
