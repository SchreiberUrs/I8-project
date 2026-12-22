# REPORT-C-0002: S2 radial-criticality test (C2.1) and start of S1 (C2.2)

Track C, Claude worker, 20 Nov 2026 07:56Z–08:50Z. Instruction: `inbox/INSTR-C-0002.md`. Interim notes:
- NOTE-C-0002-1: plan.
- NOTE-C-0002-2: C2.1, with addendum.
- NOTE-C-0002-3: kernel pole orders.

Labels as before: **proved** = exact certificate or complete argument under stated premises; **conditional**; **heuristic**.

## Verdicts (first)

**C2.1 (S2): (a) on the question posed — a radially critical component exists, for this source and for every Ward word. (b) on admissibility — whether E_c is inadmissible is not decided.**

*(a) Proved, under premises P1–P4 below.* The E_c apex shell term ∫[dZ](Qρ_ε) h_n J(Ω) X^m has a radially critical (e = 0) component, with ε-exponent exactly 0 at m = 0 and n = 21 − ρ_Ω.
- For the m = 18, k = 6 Ward word this is n = 15, which is A's "critical r¹⁵ term of h".
- The same holds for every CK Ward word (one λ² gauge parameter, the rest physical λ³ externals), at every multiplicity, loop order, proper time and loop momentum.
- There is no degree suppression anywhere, so **S2 cannot prune**.
- There are no separate joint-corner resonances: every component has e = 0, and the corner is just the τ → 0 end of an apex term that is present at all τ.
- Mechanism: under the apex scaling S'' (λ, λ̄ → s, r → s²; θ, x and momenta fixed), weight minus ghost number equals 2(β+ρ), where β is the net λ̄ count and ρ the net r count. β+ρ vanishes for:
  - every term of Karlsson's b, R, T (eq. 4.4a–c), and for B, BRR and BTRR;
  - h_n for all n, Qρ, and J = [Q,E_0];
  - minimal externals;
  - CK's loop measure λ⁷d⁹D^I (1212.5175 eq. 3.13) and loop regulator {Q,χ}, χ = −k(NS + N_abS^ab). Ghost(χ) = −1 forces S = λ̄s.

  Only the nonminimal regulator terms λλ̄ and rθ carry β+ρ = +1. In the shell term h can supply all missing r's, so the regulator is not needed and the exponent is 2(β+ρ)(Ω) = 0. The θ-saturation condition θ_Ω = 10 + ρ_Ω is the same for every m.
- Calibrated by the same count:
  - Berkovits–Nekrasov 10D: λ³ξ^{-k} converges iff k ≤ 10;
  - Karlsson's 11D bound: λ⁷ξ^{-k} converges iff k ≤ 22;
  - a CK amplitude with ρ operator r's has apex exponent 46 − 2ρ, which is ≥ 16 since ρ ≤ 15 and marginal only at the excluded ρ = 23. This matches Karlsson's correction of the r²³ assumption.
- C2.2 verifies P2 at tensor level: the exact scalings of all kernel terms match these counts.

*(b) Not established.* Whether the Cartan-singlet coefficient of that component — the unit-mass relative trace Tr_rel J(Ω(τ, ℓ)) — is nonzero at finite τ, and whether its τ-dependence integrates to a local term. So "E_c is inadmissible" is **not** proved.
- Proved corollary: E_0 has no apex term (exponent 2(22 − ρ) > 0), but its Ward defect −∫J(Ω) is also present at every τ.
- Precise statement: E_0 (respectively E_c) is admissible as a local scheme only if the finite-τ Cartan residue J(Ω) (respectively its relative trace) vanishes or integrates to local terms. This is a coefficient question.
- Its cheapest decisive instance is a one-loop Ward word on a maximal cut, which is finite-τ by construction. That is the S1 computation.

*Premises.*
- P1: nonminimal measure weights [dλ] ~ λ⁻⁷d²³λ, [dλ̄] ~ λ̄⁻⁷d²³λ̄, [dr] ~ λ̄⁷∂_r²³ (the last from Karlsson).
- P2: the term content of eq. 4.4a–c.
- P3: minimal external representatives.
- P4: E_0 built on a homogeneous normal coordinate.
- *Not covered:* CK's own η-smoothing with f, f̄, g, ḡ (1212.5175 eq. 3.7), and A's tangent r-shift (independent-shift) smoothing. Their S''-covariance is unchecked.

**C2.2 (S1 start): (b) progress.** Exact kernel data and a halved one-loop budget are done. The gravitino lift is not done: the natural ansatz fails (exact negative result).

1. *(proved, exact)* **Coefficient tensors** of every term of b (b₀, b₁ₐ, b₁b, b₁c, b₂ₐ, b₂b, b₃), R (R₀, R₁, R₂) and T are built in A's Clifford frame. Each numerator polynomial is checked at an extra point, and the exact scaling under λ→2λ, λ̄→3λ̄, r→5r reproduces the λ/λ̄/r counts.
2. *(proved on the tested fixtures; general by Spin covariance along pure normal lines)* **Holomorphic Cartan-normal pole orders.**
   - Fixtures: pure normal lines e₀ + t·v (v = e₇, e₂₈) with λ̄ ∈ {e₃₁+e₂₄, e₃₁+e₃}, plus three Spin-unipotent images (5, 8 and 15 nonzero entries). η = 32t exactly on all of them.
   - Orders: b₀ 1, b₁ₐ 2, b₁b and b₁c 1, b₂ₐ and b₂b 2, **b₃ 2**, R₀ 1, R₁ 2, **R₂ 2**, T 3; B has a simple zero.
   - N_ij preserves the Cartan ideal (N(η) = N(B) = 0 at t = 0), so composing operators does not raise poles.
   - Consequence: per one-loop corner the maximum is 5 (b₁ₐR₁R₁, which needs r³). The pentagon pole is **≤ 25** (A17's bound: 45), i.e. **≤ 21** normal Taylor degrees per tensor (A17: 41). Reaching the maximum needs exactly r¹⁵, Karlsson's limit.
3. *(proved, exact; negative)* **Leading gravitino representative.** The natural θ⁴ ansatz is three Y^a = λγ^aθ times one factor linear in ψ: S1 = Y³(θγ_bcψ_a) and S2 = Y³(θγ_abc^dψ_d), with S3 = Y³(θγ_abcγ^dψ_d) = S2 + 3S1 identically by the Clifford algebra. Q₀S1 and Q₀S2 have rank 49 each and are not proportional, so **no nonzero combination is Q₀-closed**. On γ-traceless ψ, S2 = −3S1 and Q₀S1 still has rank 49. So the correct representative involves other λ-bilinears, such as λγ^abθ. It also cannot be found pointwise: at fixed λ ≠ 0 the Koszul complex of ι_λ is acyclic, so the class is an obstruction to polynomial extension in λ. The formula has to be taken by hand from Ben-Shahar–Guillen 2305.19898 eq. (4.31); my tools cannot extract it reliably. It can then be checked with `C0002_gravitino.py` (`Q0_image`, cone points, A's 128 physical states on line 1).

**What remains for S1, with realistic estimates.**
- (i) θ-expanded representatives of the 128 gravitino states, the four flux externals and the λ² gauge parameter (or the homotopy Y), up to the saturation order θ_Ω = 10 + ρ_Ω ≤ 25: **1.5–3 researcher-days** with the paper's recursion in hand; longer if rederived.
- (ii) CK loop closure with loop variables (p^I, D^I, N^I, N̄^I, S^I), regulators e^{{Q,χ}} and e^{−X}, and Berezin integration over θ (32) and D^I (9): **≈ 1 day**.
- (iii) Cartan blow-up chart, 6-dim angular fibre (A's moments 1/dim S_(k,k)C⁵), the E_0 finite part and residue, and the E_c apex term with h's n = 21 − ρ: **≈ 1 day**.
- (iv) Assembly on the rank-one cycle 0,61,9,0,4,0, with the component harness `C0001_line_complex.py` as the control: **≈ 0.5 day**.
- CPU: 10³–10⁵ s (Taylor degree ≤ 20; kernel tensors ≤ 23×32×32).
- **Total ≈ 4–6 researcher-days** for one exact defect number.

## Successors
- **S1′ (decisive).** Compute both defects for a one-loop Ward word on the maximal cut: E_0's −∫J(Ω) and E_c's Tr_rel J(Ω). A nonzero value means the prescription is not an admissible local scheme and not a G1 representative. Zero for all five gauge-parameter placements is evidence for descent.
- **S1a (first and cheap).** Transcribe eq. (4.30)–(4.32) and the recursion (4.18)–(4.20) of 2305.19898 by hand, then verify Q-closure with the C0002 routines.
- **S2′.** Repeat the weight count for CK's own η-smoothing. If that smoothing is β+ρ-neutral, the C2.1 conclusion holds for it unchanged.
- **Strategy.** Under E_c every Ward word is apex-marginal, so the "unit mass" is not a joint-corner peculiarity. Whether a CK scheme preserves the Ward identity is exactly whether finite-τ Cartan residues vanish. Decide this on the one-loop cut before any further two-loop corner work.

## Reproduction and hashes
From `two-loop-C/work/`. The scripts import track A modules read-only from `../../two-loop-A/work`.
- `python -B C0002_degrees.py`: < 1 s, pure Python. Replayed byte-identically on the shared VM.
- `C0002_kernels.py`: about 65 s, numpy int64; needs python-flint via A0017_physical_cut.
- `C0002_gravitino.py`: about 4 min.

Environment: my cloud sandbox, one process, Python 3.13, python-flint 0.9.0, numpy 2.5.3. The manifest `work/C0002-manifest.json` has SHA-256 016da31d521e01e03f414163ff819c5a53fabface773564ec310e9066a084c5b.

| file | SHA-256 |
|---|---|
| `C0002_degrees.py` | 8c561396d293534b1b74b6af7ef34b74b5ff8963aaa41baf3e8d37530e0ce7a0 |
| `C0002-degrees.json` | 78693a54c44f44624a83a8f71e5c62e6c13c38ea44c3ada9a56a6c3c5ea3ec49 |
| `C0002_kernels.py` | 9671aa7a7f9ef985473d99edd7a0fc4c2d1b2c9be83895bab18cbacb5f26f576 |
| `C0002-kernels.json` | a2053b9619b2e6e5874c480c87edf4158054f4ac3f6bccd652b53870f6597119 |
| `C0002_gravitino.py` | 48950bde80fdfc30c2d31cd3baaa1ec04c17e79ced03aee703bddbe86b68c89d |
| `C0002-gravitino.json` | e6c9918b732b16229b205a0d9c5ed1e26af484f1f1c83efa99bbb7b5fe34ce56 |

Literature (metadata only, no PDFs copied):
- Karlsson, arXiv:1412.5983 v3: eq. 4.4a–c, footnote 1 (nonzero modes of N), footnote 19 (b₂, b₃ signs), [dr] ~ λ̄⁷∂_r²³.
- Cederwall–Karlsson, arXiv:1212.5175 v2 §3: loop variables (3.9), λ⁷d⁹D^I (3.13), regulator {Q,χ}, η-smoothing (3.7), ψ of ghost number 3, quartic vertex (λγλ)(Tψ)ψRψRψ.
- Ben-Shahar–Guillen, arXiv:2305.19898 v1: Harnad–Shnider-like gauge, recursions (4.18)–(4.20), U⁽³⁾ expansion (4.30)–(4.32).

## Note on interim notes
NOTE-C-0002-2's addendum supersedes its premise (P5): the CK loop regulator is β+ρ-neutral. A stray draft file was moved from `outbox/` to `work/scratch-report-draft.md`; it contains no content.
