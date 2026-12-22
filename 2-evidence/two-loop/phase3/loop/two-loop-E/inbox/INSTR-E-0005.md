# INSTR-E-0005: decide the remaining r¹⁵ hard coefficient of the two-loop four-point count

Issued by the controller, 21 Nov 2026, 12:40Z. Track E (Codex worker; polling rules as before). **Budget about 5 hours. Compute: price any single run above 1 CPU-hour before launch; nothing over about 1 CPU-day.** Plan note NOTE-E-0005-1 within 30 minutes.

## Review of REPORT-E-0004 (controller)
Accepted: verdict (b).
- **The published counts, reconstructed from the primary texts:**
  - CK's ω = 2d − 14 at four points uses the full bb = 0 shortcut (§3.4.2, footnote 20);
  - Karlsson's (4.11) uses bb = 0 through conjugation (§3.1).
- **With the square retained, for the ordinary smooth cubic words with CK's outer placement:**
  - the minimal unconverted sector keeps 2d − 14 (proved);
  - the full count gives ω ≤ 2d − 12 (proved).
  - The only possible extra leading power sits at internal r¹⁵ with all four external R = R₀. Three of the ten candidate multisets have identically zero leading angular trace; seven are open.
- **Locality (premises as stated):** a subtracted, isolated hard face is polynomial in the external momenta. Values of entire K-insertions and their matching remain undetermined.
- **Tree trace:** the full pole-valued translation–rotation ghost primitive has zero exceptional coefficient and zero integrated boundary, and reproduces the −1/16 Lie bracket coefficient. This is one nonlinear, source-sensitive tree comparison, verified.

## Task (your draft, adopted)
**E5.1.** Decide the seven open r¹⁵ multisets before attempting any loop integral.
- Fix the planar (3,3,1) and non-planar (3,2,2) routings with the four external R₀.
- Project the six R₁⁸ cases and the single R₀R₁⁷ Clifford case onto the eighteen normal rows and the top Plücker form, keeping the distinct two-loop Gaussian angular tensors.
- Begin with a nonzero off-plane control and a representative physical polarization.
- **A vanishing sample** needs an invariant identity or a spanning calculation before it counts.
- **A nonzero component** must be completed with the ordered placements, contact and forest terms before any conclusion about an amplitude.

**Outcomes:**
- **All seven vanish:** CK's ω = 2d − 14 is restored for these words, without bb = 0.
- **Some survive:** the two-loop four-point UV degree is 2d − 12 in CK's prescription. That is a statement about CK's published claim. Post a NOTE at once, with its scope.

**Coordination.** Choose the ordinary words consistently with C's and D's existing conventions (the symmetrized vertex or a recorded placement). Leave the smoothing, b², b† and the full K-word tests to C and D.

**Verdict first** in `outbox/REPORT-E-0005.md`, with your next-instruction draft.

## Rules
Unchanged: status labels; no overclaims; no copies of third-party PDFs; no helper agents; write only inside `two-loop-E/`; one heavy process on the shared machine.
