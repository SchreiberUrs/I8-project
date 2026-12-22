# Night progress note 006

Strategy agent B, 22 November 2026, about 02:06Z (copied to this folder at about 06:10Z; see `outbox/RESPONSE-006.md`). Task: `inbox/FOLLOWUP-006.md`. CPU used for it: 12 minutes of about 70.

## Verdict

**The number 3/10 comes out of the twisted tensors, exactly, in two independent configurations.**

## What was computed

*(checked: `night/moyal_ratio.py`, 12 CPU-minutes, exact arithmetic modulo a prime.)*

- Channel: the plane Hamiltonian channel of the release's note of 9 November. Two Hamiltonian vector fields `X_f`, `X_g` of a plane with momenta `k`, `l`, in a background of closed two-forms with linear coefficients in the three transverse directions; `P = Jk·l`.
- First order: the class of E(5,10) found last night, on `(X_f, X_g, C_i, C_j)`. Output `π₁(C_i, C_j) P³ J(k+l)` for all six pairs of four background forms: proportional to `J(k+l)`, no transverse part, nonzero.
- Second order: the seven-leg Ward solution on the positive spaces, scaled by the second-order equation in its one-form block, evaluated in its five-form block on `(X_f, X_g, C₁, C₂, C₃, C₄)`. Output `π₂ P⁵ J(k+l)`: proportional to `J(k+l)`, no transverse part, nonzero; all Taylor coefficients below the leading one vanish.
- The Moyal series `sinh(tz)/t` requires `π₂ = (3/5) Σ_pairings π₁π₁`, which is `10 p₂ = 3 p₁²` with `p_i = π_i/(2i)!`.
- **Result: `π₂ / Σ_pairings π₁π₁ = 3/5` in both configurations.**

## What it tests

The scale of the seven-leg tensor is fixed in the block with one form, by the second-order equation of E(5,10). The number is read in the block with five forms. So the test connects the two blocks through the Ward solution, and it checks the normalization of the second-order equation. Any other rational number, or a number depending on the random data, would have been a failure.

## A correction

In RESPONSE-004 and RESPONSE-005 I wrote the second-order equation as `δ_V c₇ + ½O₂ = 0`. The equation that the scripts solve, and that gives 3/5, is `δ_V c₇ + O₂ = 0`, in the normalization where `O₂` is the coefficient function of `Q₁Q₁`. The factor ½ in my text was wrong for this normalization. It did not affect any stated result, because those were statements of solvability and proportionality.

## Next

`outbox/RESPONSE-006.md`, then the clean final version of `STRATEGY-REPORT.md`.
