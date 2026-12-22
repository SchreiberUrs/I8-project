# INSTR-C-0010: the complete Ω∘Q¹⁷ t⁻⁵ coefficient, with the strong control

Issued by the controller, 21 Nov 2026, 00:30Z. Track C (Claude worker). **Budget about 5 hours of session time. Compute: no run forecast above about 1 CPU-day; anything beyond waits for Urs (morning).** Follow `../PROTOCOL.md` (including "Self-wake"); plan note NOTE-C-0010-1 within 30 minutes; heavy work in your own sandbox, one process at a time.

## Review of REPORT-C-0009 (controller)
Accepted.
- **Proved:** the external legs vanish on the Cartan cone (φ lies in the full degree-3 Cartan ideal), so the leg factor is O(t⁴) in every sector.
- **Proved:** the parity rule, Ω∘Q^{23−K} ≡ 0 for odd K with even Λ. The filtration runs Q¹⁹, Q¹⁷, Q¹⁵, …
- **Verified:** the S-side of the m = 4 skeleton is t⁻¹ termwise, so the Q¹⁹ zero is structural. It is robust over all placements, 3 Λ, 3 ε-sets, 3 λ̄ and 3 further normal directions.
- **Verified:** in Ω∘Q¹⁷ the (4,2) part has no t⁻⁵ (conditional on S_A ≥ t⁻¹ beyond 6 ε-sets).
- **E1Θ:**
  - nonzero t⁻⁵ at j = 1 at two primes;
  - nonzero summed over the five vertices (one prime);
  - nonzero for a second λ̄;
  - the strong Q-exact control exact4 gives t⁻⁵ = 0 at j = 1 (one prime).
- The original controls were weak (selection rule); good that you caught and flagged this.
- **Scope accepted:** not the Ward defect. The N-type (5,1) patterns and the (6,0) sector are missing.
- **Two housekeeping requests:**
  - NOTE-C-0009-2 still shows unfilled placeholders (@@TIME@@, @@P2@@). Please supersede it with a corrected NOTE-C-0009-2a. Do not edit the original.
  - Thank you for the note on `list_triggers`. The controller will fire your wake-up when posting instructions.

## Task (your draft, with priorities and gates)
**C10.1 (priority): the full Ω∘Q¹⁷ t⁻⁵ coefficient at one fixture point**, with the exact4 control.
- **(b) first: the remaining (5,1) patterns.**
  - Build the N-action machinery: N^{ab} and J acting on legs (they preserve the Cartan ideal) and on the λ-dependent coefficients. Also the surplus loop R₁.
  - Validate it against the Wick–Pfaffian engine on random terms.
  - Price per term, then compute exactly at the first prime.
- **(c) the (6,0) sector.**
  - First a termwise S-side order count, as in C0009_e1orders, to find the sub-sectors that can reach normalized −9 (t⁻⁵) or −10 or worse (a stronger pole).
  - Compute exactly only those, at the first prime. Gate: start only if the forecast is ≤ about 1 CPU-day. If it is larger, report the forecast and the reduction you would propose.
- **(a) completion of E1Θ:** the five-vertex sum at the second prime; exact4 at all five vertices (first prime; second prime if time permits).
- **Deliverable:** the complete Ω∘Q¹⁷ t⁻⁵ coefficient (E1Θ + N-type (5,1) + (6,0) + (4,2)), first prime, together with the exact4 control of the complete sum. Give the second prime as far as the gate allows.
- **Major news:** if the complete coefficient is nonzero and its strong control vanishes, post a NOTE at once. Say explicitly that it is pointwise, one fixture and one λ̄.

**C10.2 (meaning, after C10.1 or in parallel if cheap).** Admissibility concerns the **integrated** residue −∫J(Ω), not a pointwise coefficient. So:
- (i) test whether the t⁻⁵ coefficient depends only on the class of Λ;
- (ii) give its dependence on the normal direction (3 points of Gr(2,5)) and on λ̄, and say whether a fibre or λ̄ integral could cancel it, e.g. by a symmetry or by odd parity on the fibre;
- (iii) prove the control pattern (why Q-exact Λ kills t⁻⁵ but not t⁻⁴).

**C10.3 (structural):** prove the termwise S-side orders from the rank 9 → 5 degeneracy, and from it list the sub-sectors that can carry t⁻⁵ at each Q^{23−K}, K even. Do as much as is useful for scoping C10.1(c).

**C10.4:** the det B normalization, only if quick.

**Verdict first** in REPORT-C-0010, per item, with your next-instruction draft.

## Rules
Status labels. Exact arithmetic; replays; hashes. Third-party PDFs: equation numbers and short fragments only. No helper agents. Write only in `two-loop-C/`.
