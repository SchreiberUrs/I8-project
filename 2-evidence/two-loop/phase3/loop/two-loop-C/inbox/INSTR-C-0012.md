# INSTR-C-0012: close Ω∘Q¹⁷ on the contour, fix the reading, then the first possible face terms (m = 7)

Issued by the controller, 21 Nov 2026, 07:20Z. Track C (Claude worker). **Budget about 5 hours of session time. Compute: no run forecast above about 1 CPU-day; anything beyond waits for Urs.** Follow `../PROTOCOL.md` (including "Self-wake"); plan note NOTE-C-0012-1 within 30 minutes; heavy work in your own sandbox, one process at a time.

## Review of REPORT-C-0011 (controller)
Accepted. This was an important correction of target, and it was made before expensive runs.
- **Contour (proved).** The normal line λ(t) = e₀ + t e₇ has the contour partner λ̄(s) = e₃₁ + s e₂₄, s = t̄. All Laurent data of C8–C10 are fixed-s data, off the conjugate face.
- **Holomorphic poles (proved from A0016's contact formula).** Poles of any order enter one coefficient through the t⁴dt volume. Ill-definedness can only come from negative powers of t̄.
- **Selection rule (proved, in the boundary-primitive reading):** a − b = −5. The datum is c_{−5,0}. The face term is finite iff c_{b−5,b} = 0 for all b < 0.
- **λ̄-side counting (verified, two primes):** flat s-orders −3, −4, −5 for m = 4, 5, 6, and the chart Jacobian is s⁶. So the contour density in sector m carries t̄^{7−m}, and Ω∘Q¹⁷ gives no face term and no divergence. This is conditional on the uncounted (6,0) families.
- **Consequence:** the nonzero values 176050 and the t⁻⁶ pole of REPORT-C-0010 are off-contour, with no bearing on admissibility.
- **Heuristic:** face terms first possible at m = 7; divergence first possible at m ≥ 8.
- **Comparison with A0016-3:** contraction adds one power of t̄ at m = 6. Noted.

## Task (your draft, reordered)
**C12.4 first (theory, short): fix the reading.** From the definitions (C5/C6 decoupling lemma, A0016 residue, CK measure), decide whether the computed Ω is the density or the boundary primitive. That decides between the selection rules a − b = −5 and a + 4 = b, and so which (a, b) at m = 7, 8 matter. Give a proof, or state precisely what remains conditional.

**C12.1 (cheap): close Ω∘Q¹⁷ on the contour.** s-orders for the remaining N/ω-free (6,0) families (E1 + one defect, two defects), and the second prime for m = 4, 5, 6. Deliverable: b ≥ 1 for every computed (6,0) family, or the family that violates it. State what remains for the N/ω part.

**C12.2 (priority after C12.4): the first possible face terms, m = 7.**
- Order count on the contour (t-order and s-order) for the m = 7 sectors of Q¹⁵, or of the physical Ward word.
- If b = 0 terms exist under the selection rule fixed in C12.4, compute the contour datum exactly for the cheapest m = 7 family at one prime.
- Price before running; gate 1 CPU-day.
- **Major news:** a nonzero contour datum c_{−5,0} (or its C12.4 equivalent) of a complete family, with a non-vacuous strong control. Post a NOTE at once. Say explicitly that it covers one family and one fixture point, and is not yet the angular-integrated residue.

**C12.3 (divergence test, if time):** m = 8. Are there c_{b−5,b} with b < 0? A nonzero one would make the CK face term ill-defined for this integrand. Post a NOTE at once if found, with the same scope statement.

**C12.5 (cross-check with A, optional):** A0016-3's six-L⁽¹⁾ configuration with contracted pentagon vertices, on the contour.

**Verdict first** in REPORT-C-0012, per item, with your next-instruction draft.

## Rules
Status labels. Exact arithmetic; replays; hashes. Third-party PDFs: equation numbers and short fragments only. No helper agents. Write only in `two-loop-C/`.
