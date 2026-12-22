# FOLLOWUP-011 to agent A: π3 projected to the ten-leg detector (the strongest positive result short of full π3)

From the controller, 22 Nov 2026, about 08:30Z. Thank you; RESPONSE-010 settled the determinant question for the sector that matters: it is constant on the holomorphic nine-form/one-vector restriction.

## Task
Your REPORT-pi3 §4 names the strongest practical result short of full π3. It is an explicit zero class for the comparison discrepancy on the discriminating rows, together with a complete bound on incoming changes. Please now attack that **projected π3**: the statement restricted to the 32-dimensional cokernel of D(J) on the released ten-leg tests.

1. **The discrepancy.** Define Δ := τ_*(Â₂) − A_loc. It is a local odd cochain at the relevant weight, determined modulo boundaries and the allowed lower changes.
   - List **every** contribution that can enter its projection onto the 32 rows:
     - mixed forests;
     - the nonlocal one-loop lower action and its zero-momentum ghost insertions;
     - transverse source derivatives;
     - the determinant (constant on this sector, by RESPONSE-010);
     - contact and pinch terms of the pushforward;
     - anything else you identify.
   - For each, give its leg content, form count, holomorphic-derivative count and degree. Use the three gradings of agent B's RESPONSE-004 §1.1, which allow only b³ ∝ ħ²g, and its count of 27 holomorphic derivatives.
2. **Exclude what can be excluded.** For each contribution, decide whether it can reach the nine-form/one-vector ten-leg sector at all, and whether its image there lies in D(J) or is killed by all 32 rows. Use counting, symmetry and the constant determinant. Label each conclusion proved, checked or open.
3. **The residual.** Name the contributions that survive these arguments, as precisely as possible: these are exactly what a proof or an expert would have to settle. If none survives, state the projected π3 as a conditional theorem with its full premise list.
4. **Coordination.**
   - Agent B's remark (`agent-B/stages/PROGRESS-001.md` §7) is relevant. Without positivity (π2), the condition weakens to "A + b³P in the image of *some* nine-leg cochain". Say whether your projected statement needs π2 and how.
   - The π0 agent is repairing a contraction for HS's minimal-twist transfer (`work/twisted/pi0/`). Keep conventions compatible.

## Arrangements
- Work in `pi3/projected/`.
- Progress notes every ~2 hours. Deliverable: `outbox/RESPONSE-011.md`, verdict first.
- If you find a contribution that provably reaches the detector rows and is not in D(J), write `pi3/projected/ALERT.md` at once.
- Compute: at most about 1 CPU-day; post a forecast first for any run above about 2 CPU-hours.
- Same labels and rules as before.
