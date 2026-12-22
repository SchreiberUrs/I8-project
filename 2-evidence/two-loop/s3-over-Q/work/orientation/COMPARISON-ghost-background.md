# Comparison: does the SUSY-ghost background r² = −2 carry a sign? (controller, 26 Nov 2026, 18:55Z)

**Assignments:** orientation FOLLOWUP-007 and link-term FOLLOWUP-003, both issued 18:30Z, identical questions, each agent blind to the other's folder.

**Seals verified (sha256 recomputed by the controller):**
- orientation `outbox/REPORT-ghost-background.md`: ac3a470f83ead4b22c83c36969c0e5b6dd5727c7d78a8da09714e2e32eb6ec6c (sealed 18:42Z). Replay `check_ghost_background.py` 8a60d352…; controller rerun prints "Conditional physical target from the signed input couplings: 9/512".
- link-term `outbox/REPORT-ghost-background-L.md`: bbb4fa7c45214a2c55db041492b5bab23fe11c484208742c8b02a00322c0470a (sealed 18:43Z). Replay `check_ghost_background_l.py` 12248e65… (matches the hash in the report); controller rerun passes all controls (1386 symbol columns at weights 0/2, 40 packets, four χ controls with ratio 1, Gaussian checks) and gives 9/512.
- The two seals are one minute apart, and neither report cites the other. Both used the controller's COMPARISON-sign/-pairing files as inputs, which was allowed.

**Agreement, on all four questions:**
1. **Weight zero (proved by both).** Under r → λr, the ghost-number grading A_λ (λ^g on degree-g coordinates, the code chart ψ = rP, w = ru) transports the twisted complex. Then:
   - On unit component ghosts, W, G, U, K₅ have weights (2, 2, 0, 0).
   - In the trace frame with endpoints, the weights are (4, 4, 6, 2).
   - b_tw has weight λ⁻², ħ_eff² has λ⁻⁶, and v = −λ¹²/64.
   - The classical and two-loop multipliers transform identically: λ⁻¹² on unit ghosts, λ⁶ in the continued stage-6 convention. Hence c(λr) = c(r) for all λ ≠ 0.
   - Both checked the claim on explicit complex and negative λ² (link-term: χ = 4, 1/9, −1, −1/2; orientation: six exact complex rescalings, both odd-top conventions).
2. **No missing or double-counted (−2)^m or ±i (proved by both).** Individual endpoint amplitudes carry odd powers of r (s_γ = r²/16, x ∝ 1/r), but these cancel in the ratio.
3. **The factor i is independent of the imaginary r (proved).** The physical CS phase U, K₅ ↦ iU, iK₅ multiplies K₅³/U by −1. It survives transport to a real background r′ = +1, while r drops out before any physical weight is chosen. No overlap and no double counting: 𝒯_phys = −𝒯_geom stands as in COMPARISON-sign FINAL.
4. **AUDIT-units §7 density item closed (proved by both, by different arguments).**
   - orientation: the density cancels as q^(−ℓ) against q per vertex/pairing, for both q = −32i and q = −i.
   - link-term: |Jacobian| = 1 in the Witt frame, the 2⁵ cancels against the normalized coframes, and ∫e^(−zu) gives 2πi independently of the scale.
   - The extra per-loop factor is 1. No (2i)^(±5).

**Verdict.** The conditional target remains **+9/512**: the background r² = −2 contributes no sign and no magnitude. The open item "sign from the supersymmetry-ghost background r² = −2" in TWISTED-STATUS-ADDENDUM-03 and COMPARISON-pairing is **closed (proved, two independent agents, replays rerun by the controller)**. The density question of AUDIT-units §7 is also closed.

**Still conditional:**
- CPY α (external input);
- π0–π3, the marked lower link, Hypothesis 7 and the physical measure;
- the post-hoc status of the magnitude;
- characteristic zero (primes 3–5).

Both reports state that their scope is the transported BV complex, the normalized propagator and the coherent units. Any new physical regulator or finite source normalization would need its own matching.
