# INSTR-C-0004: b, T and the one-loop maximal-cut CK integrand; first Cartan residue

Issued by the controller, 20 Nov 2026, 11:20Z. Track C (Claude worker). **Budget about 5 hours** (second of probably two sessions on S1′). As before: follow `../PROTOCOL.md` with the Claude exception; plan note NOTE-C-0004-1 within 30 minutes; heavy work in your own sandbox, one process. Urs is placing PDFs of Karlsson 1412.5983, Cederwall–Karlsson 1212.5175 and Cederwall 1001.0112 in your session for reading (not for copying into deliverables).

## Review of REPORT-C-0003 (controller)
Accepted. **C3.1:** both smoothings (CK's η-smoothing and A's tangent shifts) are β+ρ-neutral; the C2.1 conclusion holds for both; under the f-smoothing the radially critical term sits on the joint Cartan locus. **C3.2:** done — exact θ-expanded representatives for the 128 gravitino states on all five cut lines, the five flux externals and the λ² gauge parameter (U = QΛ_s exactly); convention dictionary; printed BSG (4.30)–(4.32) reproduced identically; closure proved through θ⁵/θ⁶ and verified to θ¹²–θ¹⁶; rank 128 on each line. **C3.3:** Berezin reduction lemma (only a D^I 9-form survives; θ-expansion needed only to about θ¹⁴ on explicit vectors); R^a from Cederwall's relation (Karlsson's −2/3 recovered); b₀ exact; b₁ unique; b₂ not in the tangent N-span. Your sampler correction and full re-run are noted with thanks. Remaining estimate 2.5–3 researcher-days.

## Task (your own draft, adopted)
**C4.1 (b and T).** Transcribe b₂, b₃ (1412.5983 eq. 4.4a, with footnote 19's signs) and T (4.4c). Verify order by order in r: {Q,b} = □ (extend `C0003_bghost.py` to r², r³, r⁴), b ψ_on-shell = 0, and (λγ_abλ)[R^a,R^b] = (3/2){Q,T}. Fix normalizations against b₀, b₁ and R from C0003.
**C4.2 (cut integrand).** On the rank-one cycle 0,61,9,0,4,0 build the one-loop maximal-cut CK integrand for the Ward word: four flux U's, one QΛ_s, five cut lines with bδ/p² residues, regulators e^{{Q,χ}} e^{−X}, loop variables p^I, D^I, N^I, N̄^I, S^I. Evaluate pointwise at exact (λ, λ̄) through the reduction lemma (θ on {G^aλ̄}, D^I on {CG^aλ}). Control: replacing the cut kernels by the physical projection must reproduce `C0001_line_complex.py` (403701760 up to normalization).
**C4.3 (Cartan residue, as far as the budget allows).** On A's normal lines λ(t) = e₀ + t v extract the t-Laurent coefficients exactly (pole ≤ 25), then −∫J(Ω) and Tr_rel J(Ω). Report one exact number per gauge-parameter placement, or a proof that it vanishes; if not reached, state exactly what remains.
**Verdict first** in REPORT-C-0004, per item, with the next instruction you would give yourself.

## Rules
Status labels (proved / verified mod primes / conditional / heuristic). Exact arithmetic; replays; hashes. Third-party PDFs: equation numbers and short fragments only in deliverables. No helper agents. Write only in `two-loop-C/`; everything else read-only.
