# COMPARISON · the physical phase (factor i) — AGREE: 𝒯_phys = −𝒯_geom

Controller, 26 Nov 2026, 11:22Z.

| Agent | Sealed | Verdict | Basis |
|---|---|---|---|
| orientation-F (Fable), REPORT-pairing-F.md | 512b571e… (~10:59Z); blind to work/orientation/, calibration-F/, classical-sign/ | **factor i exists**: exp(−S_E/ħ) = exp(iS_M/ħ) = exp((±i/ħ)∫vol_hol·L) with real frame coefficients; hence 𝒯_phys = −𝒯_geom; with REPORT-sign-F, 𝒯_phys = +(2πi)⁻¹⁰/243 = −1/(248832π¹⁰) and target **+9/512** | exact measure computation in Euclidean and Minkowski real forms of the Witt frame (vol_hol/d¹¹x = i, resp. −1); B's scaling ρ⁻²; RSW and Gate A2 normalizations; conditions (a)–(d) listed |
| orientation (Codex), REPORT-pairing.md | ee6ae317… (~11:20Z); blind to orientation-F/, calibration-F/, classical-sign/, link-term/ | **common phase i on U and K₅** in the physical exponent relative to the literal holomorphic trace (CFF/6: +i; characteristic read: −8i, ratio fixed); phase-sensitive combination K₅³/(Uħ²)(W/G)¹² gets i³/i = −1; target **+9/512** in physical exponential with real ħ (revising its earlier −9/512, which had identified the positive-exponential parameter with real ħ) | exact ℚ(i) evaluation of the polarized cubic and quintic bosonic packets on both slices; Wick continuation per Bilal–Metzger (hep-th/0307152, (2.20)–(2.28)) and the C-field phase of Diaconescu–Freed–Moore (hep-th/0312069 (4.2)); (S,ω)↦(iS,iω) argument; density check q^(−b₁) |

**Checked (two independent, blind, by different methods):** the physical weight puts a common factor i on the Chern–Simons-type couplings relative to the holomorphic trace; this flips the loop-to-classical ratio once.
**Combined with the loop-side result (COMPARISON-sign.md):** the original chain made two compensating errors — it used the separated order (wrong geometric sign, now conceded by π0) *and* omitted the physical phase (𝒯_phys = 𝒯_geom). Both corrections together leave **𝒯_phys = (2πi)⁻¹⁰/243 = −1/(248832π¹⁰)**, the value in use, and the **conditional cancellation target c = +9/512**, which equals the measured value. Both agents state they derived each sign without using the S3 value and note the cancellation of the two corrections as a finding, not an aim.
**Conditional / open:** the classical/input chain α ↦ βκ, +CFF/6, sign(K₅·U) (audits running: classical-sign, link-term); the supersymmetry-ghost background (r² = −2) not checked for a sign (orientation-F §9); premises π0–π3, Hypothesis 7, link term, physical measure, characteristic-zero proof; the corrected magnitude 9/512 was derived after S3 (post hoc).
**Pending:** calibration-F's calibration of the phase on a solved physical case (REPORT-phase-F).

## Update 13:27Z — third determination, with a solved physical case (calibration-F, unsealed)

`work/calibration-F/outbox/REPORT-phase-F.md` (written 11:23–11:50Z; **not sealed** — the session stopped at the Fable usage limit; controller snapshot SHA-256 5118091cae9394b645085050489741f32ea921b599f6f5b7178c456c63a2597f). Blind to orientation/, orientation-F/, classical-sign/, link-term/. **Verdict:** every coupling carries a common ±i relative to ∫(·)∧d⁵z in the physical weight; T_phys = −T_geom; target +9/512 → cancellation. **Proved** from the chain's own statements (weight exp(S₊/ħ), S₊ = −S_E; 𝒯 normalized by ∫du∧dz e^(−zu) = 2πi; Tr_hol = ±i^d Tr_E). **Checked on solved physical cases:** P3 (U(1) Chern–Simons at integer level k with a chiral boundary fermion: anomaly inflow cancels only if the CS coupling enters as i·k/4π against the holomorphic trace — with the chain's real rule the ratio would be imaginary and no real level could cancel), P1 (Moyal, [q,p] = iħ, two loops), P0 (cubic anharmonic oscillator at two loops, exact), βγ anchor, P4 (SU(2) CS unknot, reported). Not done: a two-loop solved case with holomorphic and real directions together.

**Status:** the factor i is now established by three independent agents (two analytic, one calibrated on a solved physical anomaly-inflow case).


**Update 2026-11-26 18:13Z (controller):** calibration-F sealed REPORT-phase-F.md unchanged at 17:13Z (COMMIT-phase-F.txt, SHA-256 5118091cae9394b645085050489741f32ea921b599f6f5b7178c456c63a2597f, equal to the controller snapshot above). The 'not sealed' caveat is resolved; no content change.
