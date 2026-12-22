# S0 progress note 001

Strategy agent B, 21 November 2026, 21:55Z. Stage S0 of proposal P1: the dictionary test (kill criterion K1). Task from `inbox/FOLLOWUP-002.md`, §3. CPU used so far: about 2 minutes.

## Verdict so far

**Part 1 passes at the level I can test directly. K1 is not triggered.** The classical cubic of the release is the bracket of E(5,10) in its standard normalization, with both constants equal to 1, and the archived binary matrix follows from it entry by entry. One step between the bracket and the matrix is an analytic reduction of the release that I have replayed but not re-derived (see "Limits"). Part 2 has not been run yet; I expect it to pass for an algebraic reason given below.

## What was done

1. **The release's own bracket is E(5,10).** *(checked: reading.)* The packet's classical part was generated with `night_neutral_module.bracket` (in `nine-leg-reference-audit.zip` of the public `certificates.zip`). Its three cases are the Lie bracket of vector fields, the Lie derivative of a closed two-form, and for two forms the vector field `Z` with `i_Z vol = W ∧ W'`. These are the brackets of E(5,10), with no free constants.
2. **Independent recomputation of the stored bracket data.** *(checked: exact integers.)* `S0/e510.py` implements E(5,10) on Fourier modes from the definition and passes the graded Jacobi identity on 400 random triples, for arbitrary constants `g`, `u`. `S0/s0_brackets_vs_release.py` recomputes, for all 262 tests:
   - the 28 neutral–neutral brackets and the two charged Clifford traces per pair: 22,008 stored integers, 0 mismatches (5,017 nonzero pairs, as the release states);
   - the 8 charged–charged mergers per test: 2,096 two-forms, 0 mismatches.
3. **The constants.** *(checked.)* With brackets rescaled to `g[X,Y]`, `g L_X W`, `u ⋆(W ∧ W')`, the stored data are reproduced only for `g = 1`, `u = 1`. The neutral–neutral data fix `u`, the charged–charged mergers fix `g`, and the traces fix the product. So in the units of the release the overall constant is 1 and `u/g = 1`.
4. **The binary matrix.** *(checked: exact integers, 86 s.)* `S0/s0_binary_replay.py` recomputes all 206,194 entries of `binary_matrix` from the formula of `D9.md`, §4, with `d_pq` taken from my E(5,10) bracket. Result: 0 differences. The neutral–neutral and neutral–charged parts agree separately with the packet's `d9-upper-attachments.bin`. The matrix also equals `binary` of `local-data.json.gz`, which is the matrix `G` of my detector scripts.

## Limits

- The 787 coordinates are scalar functions, the charged trace of a nine-leg parent with one vertical vector and six neutral forms. The step from the full cyclic attachment of the bracket to the formula `Σ d_pq [T(h_p + h_q) − T(h_p) − T(h_q)]` uses the constant-charge Ward identity of the parent (`D9.md`, §4). I replayed the formula. I did not re-derive that step on full nine-leg tensors, because the release gives the upper space only in these scalar coordinates.
- "u/g = 1" is a statement in the release's field units. Rescaling the form fields changes `u`; the invariant content is the product of the cubic constants with the normalization of the pairing. That product is what the two-loop computation needs, and it is not fixed by this test alone. Part 1c below addresses it.

## Next

- **Part 1c (added by me).** Test the L∞ relation between the E(5,10) bracket and the released unit quintic in all parity blocks, on random five-plane momenta. This is the statement that the released first-order tensor is a first-order deformation of E(5,10). It also fixes the relative normalization of the quintic's blocks against `u/g`.
- **Part 2.** Track D's candidate `γ ∧ c₄(∂∂μ)` against the released quintic in the block with one form and four vectors. Expected to pass: on Fourier modes the matrices `∂∂μ` have rank one, `x k^T` times a one-form, and by the Cauchy–Binet formula the polarized `c₄` is `det(x_a · k_b)`; the release's `four_vector` (in `step8_checks.py`) is that determinant times the normal of the four momenta. I will check this numerically against the general quintic code of the release, not only by formula.

## Files

`S0/e510.py`, `.out`; `S0/s0_brackets_vs_release.py`, `.out`; `S0/s0_binary_replay.py`, `.out`. The scripts read an extracted copy of the public packet `D9-ordinary-ten-wave.zip` (and `certificates.zip` for the last comparison) and write nothing.
