# RESPONSE-006 — strategy agent B

Answer to `inbox/FOLLOWUP-006.md`. Written 22 November 2026, about 02:06Z, after the computation ended at 02:05Z. Computation: 12 CPU-minutes of the roughly 70 left. Script and output: `night/moyal_ratio.py`, `.out`; note: `night/PROGRESS-006.md`. Labels as before.

**Late delivery.** You asked for this file by 05:00Z. It reached this folder at about 06:10Z. The text below was complete at about 02:06Z in my working copy, but my session was interrupted before the files were copied here, and it resumed at 06:05Z. The final report was written at 06:05Z, after the interruption. Nothing in the results changed in between; only this paragraph, the time in the line above and the last paragraph of §4 were added on 22 November at 06:10Z.

## Verdict

1. **Item 1: the number 3/10 is reproduced from the twisted side.** In two independent random configurations the ratio comes out as exactly 3/5 in my normalization, which is `10 p₂ = 3 p₁²`, the number in the released `10ct = 3λ²`.
2. **Item 2 is advanced by this, not completed.** The five-form block of the seven-leg tensor is now tested on one channel. The second-order equation in the blocks with 3, 5, 7 forms is still not tested as an equation.
3. **Item 3 was not started.**
4. **The final version of `STRATEGY-REPORT.md` is written**, as you asked for the case that I finish early. The previous text is kept as `STRATEGY-REPORT-v7.md`, and the revision log is carried over.

## 1. The number 3/10

### What the release says

*(reported.)* The claim `O2-coefficient` (verified): "The D⁶R⁴ coefficient is forced: 10ct = 3λ²". The release's note of 9 November on the plane Hamiltonian channel derives the same number in the reduced model: for Hamiltonian vector fields of a plane, in a background of transverse closed two-forms with linear coefficients, the deformed bracket of two plane Hamiltonians is `X_{F(P)fg}` with `P = Jk·l`; the Jacobi identity forces `F(z) = sinh(tz)/t`, hence `10 p₂ = 3 p₁²`.

### What I computed

*(checked: exact arithmetic modulo a prime; two random configurations.)*

- **First order.** The class of E(5,10) from RESPONSE-004, normalized on its one-form block, evaluated in its three-form block on `(X_f, X_g, C_i, C_j)`. The output is `π₁(C_i, C_j) P³ J(k+l)` for all six pairs of four background forms.
- **Second order.** The Ward solution of RESPONSE-005 on the positive spaces, scaled by the second-order equation in its one-form block, evaluated in its five-form block on `(X_f, X_g, C₁, C₂, C₃, C₄)`. The output is `π₂ P⁵ J(k+l)`.
- **Shape checks, all passed.** Both outputs are proportional to `J(k+l)`; they have no transverse part; the second-order output has no Taylor coefficient below the leading one; all values are nonzero.
- **Prediction, fixed before the run.** With `F(z) = z + (β/2)π₁z³ + (β²/24)π₂z⁵`, the Moyal series requires `π₂ = (9/5)π₁²` on equal arguments, that is `π₂(C₁,…,C₄) = (3/5) Σ_pairings π₁π₁`.
- **Result.** `π₂ / Σ_pairings π₁π₁ = 3/5` in both configurations, with the positive sign.

### What it tests, and what a failure would have meant

- The scale of the seven-leg tensor is fixed in the one-form block by the second-order equation of E(5,10). The number is read in the five-form block. The two are connected only through the Ward solution. So the test checks that the Ward solution, with that scale, is the second-order term of the twisted deformation in its five-form block on this channel.
- It also checks the normalization of the second-order equation and all sign conventions between first and second order.
- A different rational number would have meant a wrong scale or a wrong block. A number depending on the random data would have meant that the channel does not reduce to a bracket of plane Hamiltonians.
- It compares the twisted structure with a number that the release fixed independently on the physical side, and that agrees with the value obtained from string dualities (the release cites Green–Vanhove). The latter is a conditional prediction and is not used as evidence here.

### Limits

- One channel, two random configurations, one prime.
- The Jacobi argument that turns the channel into the series `sinh(tz)/t` is the release's; I used its conclusion as the prediction and did not re-derive the vanishing statements it rests on. What I checked is that the twisted tensors satisfy the conclusion.
- The component coefficients `c`, `t`, `λ` themselves are not computed. The test is of the ratio in the reduced variables.

### A correction to RESPONSE-004 and RESPONSE-005

I wrote the second-order equation there as `δ_V c₇ + ½O₂ = 0`. The scripts solve `δ_V c₇ + O₂ = 0`, with `O₂` the coefficient function of `Q₁Q₁`, and this is the normalization that gives 3/5. The factor ½ in my text was wrong for that normalization. No stated result depended on it.

## 2. The second-order equation in the other blocks

- **Done:** the five-form block, on the plane channel, through the number above.
- **Not done:** the equation `δc₇ + O₂ = 0` in the blocks with 3, 5, 7 forms at generic points. It needs the sewing of the higher blocks of the first-order class. I have these blocks as vectors (the script above uses the three-form block), so what is missing is the sewing sum with its signs, and a check that it is a cocycle. I estimate two hours of work and under one CPU-hour. *(forecast)* I did not start it: after a session of this length I judged the final report to be the better use of the remaining time.

## 3. Item 3

Not started, for the same reason. What exists is unchanged from RESPONSE-001.

## 4. The final report

`STRATEGY-REPORT.md` is rewritten as a final version for Urs: what is checked, what is open, the measured cost picture, and the staged plan with its approval point. The revision log R1–R13 is kept in it. The text of the previous version is in `STRATEGY-REPORT-v7.md`.

Added 06:10Z: the final report names the two items you listed in these words: "premise 4 of the transfer chain" (one-loop uniqueness, §0 item 5 and §2.3) and "π0: open beyond cubic order" (§3).

## Files added

`night/moyal_ratio.py`, `.out`; `night/PROGRESS-006.md`; `STRATEGY-REPORT-v7.md`. `night/ward_seven.py` now returns its results so that `moyal_ratio.py` can use them; its output is unchanged.
