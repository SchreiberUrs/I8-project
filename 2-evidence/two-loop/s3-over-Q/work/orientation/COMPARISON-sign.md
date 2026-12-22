# COMPARISON · sign of the loop multiplier (interim, three of four answers)

Controller, 26 Nov 2026, 09:17Z.

| Source | Sealed | Geometric joint sign | Compensating minus in the matching? | Target in the RESPONSE-056 / unit-audit frame |
|---|---|---|---|---|
| Orientation agent (Codex), REPORT-normalization.md | 4bc1a4a3… | T_joint = −T_split (78-dim joint determinant on 5 shapes; 66-dim marked sheets) | none found (positive QME defect, WW eq. 67) | −9/512 (conditional on ξ) |
| Agent A, RESPONSE-065 (+ .json) | 4c35e926… (json); sealed 09:09:51Z, before reading π0 | T_joint = −T_split; A's earlier A-T check missed the relative permutation (10 Gaussian comparisons, 130 marked sheets) | none found | −9/512 (conditional) |
| π0, RESPONSE-059-sign.md | not sealed (reply note) | **agrees**: its REPORT-pi0-integral eq. (1) omitted the five inversions | names a candidate (stage-11 left BV operator, −1/W per indexed pair, (−1)¹³), but shows a uniform inverse-pairing sign acts on C and L alike (once and 13 times), so it does not change the ratio; an extra loop-only minus would need an absolute comparison with a nonzero classical sewing, which does not exist | −9/512 in the joint geometry; +9/512 only if the classical column absorbed a conversion the loop did not (unshown) |
| Fable orientation-F | pending (blind) | | | |

**Checked (three agreeing):** the geometric sign of the joint heat-kernel integral is opposite to the separated one used for the earlier target; π0 concedes its equation (1).
**Conditional:** in the currently specified matching (classical C = −1/55296, loop L = −1/972 in unit action and pairing), the cancellation target is c = −9/512; the measured c = +9/512 (one prime, proof over Q in preparation) would then give C + cL = 2C, i.e. the projected two-loop term has the **same sign and size** as the classical term.
**Open:** the relative normalization ξ of the physical marked CJS pushforward to this geometric convention; no agent has found a compensating minus, and none has an absolute calibration that fixes it.
**Heuristic (controller):** |c| equals |−C/L| exactly. An unrelated coefficient would not; so the outcome is either exact cancellation with one sign convention still wrong, or an exact "doubling". Deciding between them needs an absolute sign calibration, not more primes.

## Update 09:48Z — first absolute calibration (Codex)

`work/orientation/outbox/REPORT-calibration.md` (888f739f…, sealed 09:41Z, blind to calibration-F): a solvable Fourier-mode BV model of the 166 theta with the published coloring, a nonzero tree cross term and a marked two-loop graph with two cycles and one real direction; the reference comes from the normalized partition function directly. **Proved for the common BV convention:** the package's joint ordered heat form gives the right loop sign relative to the tree; the separated order gives the wrong one (both in the nominal and the reflected case). No universal extra minus exists between a one-edge classical bracket and the joint two-cycle kernel. **Conditional:** with the audited couplings and CPY input, target −9/512, so +9/512 means C + cL = 2C. **Open:** the physical multiplier ξ (normalized physical marked-source matrix element vs classical sewing), and — per TWISTED-STATUS §3.4 — the *reported, never independently checked* link α = βκ/2 (Gate A2) and the +CFF/6 convention on the classical side. A classical-sign audit (Opus, work/classical-sign/) is being started for that half.

## Update 10:18Z — independent blind derivation (Fable orientation-F)

`work/orientation-F/outbox/REPORT-sign-F.md` (088563599a…, sealed ~10:16Z; did not open work/orientation/, calibration-F, classical-sign, A's RESPONSE-065, π0's RESPONSE-059-sign): **𝒯 = −(2πi)⁻¹⁰/243 = +1/(248832 π¹⁰)** relative to the +B-sewing classical term; magnitude agrees with π0, sign opposite. Located in one Koszul sign (real vs five holomorphic directions, (−1)^(5·133)); the correct kernel is the one that is the identity on a tree edge (real differential first, given the trace ∧d⁵z). Checks: S1 density ratio −1 on 10/10; S2 78×78 Jacobian ratio −1 on 30/30; S3 trees with 1–5 edges: +1 only with dw∧d⁵u. Shows that the master-equation sign convention s and real rescalings of the pairing drop out of the ratio, but **a factor i between the physical and the holomorphic pairing would reverse the sign again** (𝒯_phys = 𝒯_geom is an input). Consequence (conditional on sign(K₅·U) = −1, α ↦ βκ, magnitudes): target −9/512; measured +9/512.

**Status now:** the loop-side sign is determined the same way by four independent routes (orientation/Codex normalization, A RESPONSE-065, orientation-F/Fable, plus π0's concession) and confirmed in the common BV convention by an absolute toy calibration (Codex). The remaining places where the reading can still flip: (i) the classical/input chain α ↦ βκ, +CFF/6, sign(K₅·U) (audit running: work/classical-sign/); (ii) 𝒯_phys = 𝒯_geom, i.e. whether the physical pairing is real in the holomorphic normalization (a factor i would flip); (iii) the second calibration (calibration-F) still pending.

## Update 10:50Z — second absolute calibration (Fable calibration-F)

`work/calibration-F/outbox/REPORT-calibration-F.md` (718e52b7…, sealed ~10:33Z; did not open orientation/, orientation-F/): tested end to end on the smallest mixed case C × R, θ(1,2,2), from the *definition* of the scale-L defect (no Schwinger-face orientation), with anchors Moyal (d = 0) and βγ (d = 1) reproduced exactly. **Checked:** the two-loop constant is the joint one, T = −(2πi)⁻² at d = 1; the package's Wick, mark, chart and D_Z·I reproduce the definition; the regrouping sign (−1)^C(D,2) gives the "five transpositions" at D = 6. **Proved (reduction):** in the target, couplings enter only through K₅³/U and (W/G)¹², so the sign is the chain's sign times **(phase of the CS-type couplings U, K₅ against the trace ∫(·)∧d⁵z in the physical weight)²**. The chain assumes +1 (real +CFF/6 with the holomorphic-trace constant; 𝒯_phys = 𝒯_geom). **If those couplings carry the factor i that a Chern–Simons term carries in a Euclidean weight, the factor is −1, L = +1/972, target +9/512, and S3 reads cancellation.** No file derives this phase.

**Status:** all four loop-side analyses and both calibrations agree: *doubling in the chain as written*. The reading now hinges on **one binary: the physical phase of the CS-type couplings (U, K₅) relative to the holomorphic trace**, together with the classical/input chain α ↦ βκ. Being worked on blind by orientation-F (REPORT-pairing-F), orientation/Codex (REPORT-pairing), classical-sign (Fable) and link-term/Codex (REPORT-classical-sign-C).

## Update 11:22Z — the factor i: see COMPARISON-pairing.md

Two blind determinations (orientation-F REPORT-pairing-F 512b571e…; orientation REPORT-pairing ee6ae317…) find 𝒯_phys = −𝒯_geom (common factor i on the CS-type couplings in the physical weight). With 𝒯_geom = +1/(248832π¹⁰) this gives 𝒯_phys = −1/(248832π¹⁰) and **target +9/512 = measured** (cancellation), conditional on the classical/input chain (audits pending) and the other premises.

## FINAL 13:58Z — the sign of the cancellation target

sgn(c_target) = sgn(K₅U) · sgn(ħ_f²/ħ²) · sgn(𝒯_geom), with every factor now determined by at least two independent agents:
- sgn(K₅U) = −1 for α > 0 (βκ = 2α > 0): link-term/Codex (63e90f59…), classical-sign Fable→G1 (4a495fd1…). **Checked.**
- 𝒯_geom = −(2πi)⁻¹⁰/243 = +1/(248832π¹⁰) (joint order; π0's separated eq. (1) wrong): orientation/Codex (4bc1a4a3…), A (RESPONSE-065, 4c35e926…), orientation-F (088563599a…), π0 concedes; absolute calibrations orientation/Codex (888f739f…) and calibration-F (718e52b7…). **Checked.**
- physical weight factor i ⇒ ħ_f² = −ħ² (𝒯_phys = −𝒯_geom): orientation-F (512b571e…), orientation/Codex (ee6ae317…), calibration-F (REPORT-phase-F, unsealed snapshot 5118091c…, calibrated on CS anomaly inflow), classical-sign G1 N14 (4a495fd1…). **Checked.**

⇒ **target c = +9/512**, equal to the S3 value at the first prime: **the projected two-loop term cancels the classical β³ obstruction on the detector, in size and sign**. The original ledger reached +9/512 through two compensating errors (separated order; real weight).

**Conditional / open:** the corrected magnitude 9/512 was derived after S3 (post hoc); premises π0–π3 (interacting twist etc.), Hypothesis 7, the marked lower link k, the physical measure (supersymmetry-ghost background r² = −2 not checked for a sign), the identification of the package couplings with the physical action (first-order branch and twist dictionary); characteristic-zero equation (proof over Q in preparation: classical side proved; loop side needs primes 3–5); CPY α is an external input.
