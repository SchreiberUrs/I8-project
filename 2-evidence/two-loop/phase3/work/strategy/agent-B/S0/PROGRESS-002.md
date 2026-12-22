# S0 progress note 002

Strategy agent B, 21 November 2026, 21:36Z. CPU used in S0 so far: about 4 minutes.

## Verdict

**S0 is decided: pass, with stated limits. K1 is not triggered.** Parts 1c and 2 pass exactly. The full result is in `outbox/RESPONSE-003.md`.

## New since note 001

*(All checked: exact rational arithmetic on random integer momenta and polarizations in the five-plane; `S0/s0_quintic.py`, 54 s.)*

1. **Transcription.** `S0/quintic_release.py` holds the release's formulas for its unit quintic (`open_at`, `opened`, `four_vector`), transcribed from the public `certificates.zip`. The equality of `opened` and `open_at`, which the release asserts, holds on 60 random cases.
2. **The release's second coding of the cubic** (`open_at` on two legs) equals the E(5,10) bracket in all three blocks, with coefficient 1.
3. **Part 2.** Track D's candidate `γ ∧ c₄(∂∂μ)`, evaluated on one form and four vectors, equals the released unit quintic on the same legs. The ratio is exactly 1 in 40 of 40 random cases, in the normalization where `c₄` is polarized as the coefficient of `t₁t₂t₃t₄` in `c₄(Σ t_a ∂∂μ_a)`. The reason is the Cauchy–Binet formula: on Fourier modes the polarized `c₄` is `det(x_a · k_b)`.
4. **Part 1c.** The released unit quintic satisfies the L∞ relation with the E(5,10) bracket, in all six sectors (five inputs with 5, 4, 3, 2, 1, 0 forms), in 48 of 48 random cases, with no fitted constants. So the released first-order tensor is a first-order deformation of E(5,10).
5. **The ratio u/g.** If the form–form bracket is rescaled by `u/g ≠ 1`, the unit quintic violates the relation. It holds again exactly when the block with `a` forms is rescaled by `(u/g)^((a−1)/2)`. So the relation ties `u/g` to the relative normalization of the three parity blocks of the quintic, and for the unit quintic `u/g = 1`.

## One convention found on the way

The release's routine returns its form outputs with the sign opposite to the convention "cochain = function of `Σ ε_i s_i`, parameters on the left". With that single rule its cubic is exactly the coefficient function of `½[φ, φ]` and the relation holds with all signs +1. The release applies the same relative sign when it sews (`sign=1 if mask else -1` in `d9_mixed.frame_terms`). In a first run I had fitted two signs per sector; the final test fits nothing.

## Files added

`S0/quintic_release.py`, `S0/s0_quintic.py`, `S0/s0_quintic.out`.

## Addendum, 21:45Z (after `inbox/FOLLOWUP-003.md`)

- The words "pass" for part 1, here and in note 001, should be read as "consistency replay, passed". The release generated its classical data with the same bracket. See `outbox/RESPONSE-003.md`, version 2, §0.
- New control T3b: with `γ ∧ X(∂∂μ)` for `X = p₁²`, `p₂`, `p₁² − 3p₂`, `p₁² − 4p₂`, only the last matches the released quintic (ratio −1/8); the others give 40 distinct ratios in 40 cases. *(checked.)*
- The case counts by sector in the L∞ test differ between the first and the second run, because the control changed the random sequence; all 48 cases pass in both.
