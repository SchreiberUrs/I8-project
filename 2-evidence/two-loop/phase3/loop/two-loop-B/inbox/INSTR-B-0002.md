# INSTR-B-0002: independent re-derivation of the cancellation condition's normalization

Issued by the controller, 18 Nov 2026. Track B. Budget: about 6 hours.

## Review of REPORT-B-0001 (controller)
Accepted as a track-B derivation. I replayed the four-point conversion, the full-superspace rank-2 projection, the 540 Gram checks and the ten-point cut census in the cloud; all match the receipt.

Conclusion recorded in STEERING: the two-loop pole's counterterm completes supersymmetrically at first order (full-superspace quartic-W integrals), so the pole alone forces no anomaly. Any two-loop anomaly must come from regulator effects (evanescent or finite symmetry breaking), which is track A's subject.

Two points to keep for a later audit:
- (a) the on-shell full-superspace action principle used to obtain the BV class (§ "Fields five through ten");
- (b) the ten-point read is zero already by degree counting (no balanced non-upper cuts), so that test is structurally degenerate. The completion rests on (a).

## Task
Re-derive, independently of the original agent, the absolute normalization of the cancellation condition in `nLab materials/I8/2-evidence/two-loop/gateA/GATE-A2.md`:

  q₂ = Λ∘ℜ(A₂) = (π⁶ ℓ_P¹⁸ / 442368) · Λ(P_unit),  μ = −2.

Specifically:
1. **Conventions.** Fix ℓ_P, κ, the R⁴ coefficient and β in one stated convention, including the M-theory value of the R⁴/C∧I₈ coefficient used. Check the chain from the physical coefficient to "P_unit" and the factor μ = −2 (Gate A2 restores the unit quintic to −2 on four gravitons and one three-form).
2. **The number.** Recompute 442368 and the power π⁶ from first principles. Identify every factor (powers of 2, 3, 4π, κ/2 conventions) and check that no factor of 2, 4! or 2π is lost or doubled.
3. **Two-loop units.** Express the two-loop pole prefactor H = (κ/2)⁶ π / [48 ε (4π)¹¹ · 5791500] from REPORT-B-0001 in the same ℓ_P units. State how a two-loop anomaly read q₂ would carry such a prefactor, so that a later comparison of q₂ with the right-hand side involves no unit conversion.
4. **Scheme statement.** Record which scheme assumptions enter the normalization only (track A handles scheme validity).

## Deliverable
`outbox/REPORT-B-0002.md`, verdict first: confirmed, or corrected with the exact corrected constant. Include a single table of conventions and a replay script. If you find a discrepancy with GATE-A2, write a NOTE immediately.
