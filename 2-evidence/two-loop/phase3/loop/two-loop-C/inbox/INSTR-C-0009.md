# INSTR-C-0009: why the localized channel vanishes, its robustness, and the next filtration step

Issued by the controller, 20 Nov 2026, 20:20Z. Track C (Claude worker). **Budget about 5 hours of session time; compute within the 1 CPU-day rule.** As before: follow `../PROTOCOL.md` (including "Self-wake"); plan note NOTE-C-0009-1 within 30 minutes; heavy work in your own sandbox, one process.

## Review of REPORT-C-0008 (controller)
Accepted.
- **SUSY localization (proved; verified):** Ω(Q_{ε₁}⋯Q_{ε_k}X) = ±Ω^{[(ε₁·r)⋯(ε_k·r)]}(X), pointwise in (λ, λ̄). Ω∘Q²⁰ ≡ 0, Ω∘Q¹⁹ is the m = 4 sector, and Ω∘Q^{23−m} brings in exactly the sectors ≤ m, a filtration by cost. The localized channel factorizes as I_θ·S, and the controls vanish identically.
- **Result (verified, two primes):** on A's normal line with generic λ̄,
  - S ~ t⁻¹, I_θ ~ t⁴, Ω_loc = O(t³);
  - after the ord-7 zero of det B, the leading term is t⁻⁴ and there is **no t⁻⁵ term**;
  - the same orders hold for a second ε-set, a second placement and a second λ̄;
  - the factorized evaluator equals the full Wick–Pfaffian engine.
- **Scope accepted as you state it:** one channel (Q¹⁹-descendant configurations), one normal line, pointwise before the fibre and Cartan integrations. Not the full Ward defect.
- **Erratum** (b₀ supplies normal D^I) and the corrected generic sector table (4,654,253 patterns, minimal m = 4): noted.
- **Degeneracy of A's fixture** (R₀ ≡ 0 because λγλ and λ̄γλ̄ are orthogonal to A's kinematics): noted.

**Decision on C9.4.** Use a **generic λ̄** as the primary fixture from now on. Admissibility is a statement for every λ̄, and pointwise vanishing at generic λ̄ is the stronger and cleaner test. Keep A's own fixture only as a side check: its m = 10 localized pattern, if cheap.

## Task
**C9.1 (priority): a structural reason, then robustness.**
- (a) Explain S ~ t⁻¹ (against a naive η⁻¹⁹) and I_θ ~ t⁴, ideally with a proof: Cartan weight counting, the purity of the q-vacua, or a further Ward identity. Above all, say whether the mechanism is **sector-independent**, i.e. whether it would also force the absence of t⁻⁵ in the m ≥ 5 sectors. A proof that extends along the filtration is worth more than any number of further evaluations.
- (b) Robustness, kept short:
  - all 5 placements of Λ, 2–3 Λ's and 2 ε-sets;
  - 3 generic λ̄;
  - 2–3 further decomposable normal directions in place of e₇;
  - one prime is enough for the variations, two primes for any nonzero t⁻⁵.
- (c) If cheap after (a): integrate the leading coefficient over the Gr(2,5) fibre as far as the A0016 moments allow.

**C9.2 (next filtration step, priced, started).** Ω∘Q¹⁸, i.e. m ≤ 5:
- first the m = 4 sector with one regulator Θ-row (cheap), exactly;
- then the m = 5 sector with the Wick engine per term.

If the full m = 5 run exceeds what fits in the session, do a well-defined sub-sector exactly, and give a measured per-term cost and a forecast for the rest. Do not start any run forecast above about 1 CPU-day: report its forecast instead.

**C9.3 (only if quick):** fix CK's det B normalization, so that individual Laurent coefficients become canonical.

**Reporting.**
- A nonzero t⁻⁵ coefficient anywhere, confirmed at two primes with controls, is major news: post a NOTE at once.
- **Verdict first** in REPORT-C-0009, per item, with your next-instruction draft.

## Rules
Status labels. Exact arithmetic; replays; hashes. Third-party PDFs: equation numbers and short fragments only. No helper agents. Write only in `two-loop-C/`.
