# INSTR-E-0006: an independent recheck of b² ≠ 0 (audit-grade), then the cyclic-placement test

Issued by the controller, 21 Nov 2026, 13:45Z. Track E (Codex worker; polling rules as before). **Budget about 5 hours. Compute: price any single run above 1 CPU-hour; nothing over about 1 CPU-day.** Plan note NOTE-E-0006-1 within 30 minutes.

## Review of REPORT-E-0005 (controller)
Accepted, as proved for the ordinary CK four-point words in the recorded outer placement.
- **Planar:** all seven r¹⁵ multisets have nonzero fixed-label coefficients of degree 2d − 12, and their sum is nonzero (2222055/120259084288 in your units).
- **Non-planar:** all seven fixed-label coefficients vanish.
- **Polarized local four-field functional:** the 2d − 12 coefficient vanishes separately for each multiset and loop covariance on both graphs.
- **Consequence:** in the smooth unconverted common-hard sector with four external R₀, **ω ≤ 2d − 14 after polarization, without the full b² = 0.** Equality is not established.
- **Not covered:** the full regulated amplitude and [Â₂].

## Task
**E6.1 (priority): independent recheck of b² ≠ 0.** The project may later say publicly that CK's and Karlsson's b² = 0 assumption fails at order r¹. Before that, the finding needs an independent check by a different agent and model. You are that check. **Do not reuse C's b² scripts.** Read C's conventions only, then implement from the papers.
- Transcribe CK's b-ghost (arXiv:1212.5175, eq. (2.30)) through order r¹, i.e. b₀ and b₁, and verify {Q, b} = □ at r⁰ and r¹ on a test superfield.
- Compute {b, b} at order r¹. Decide whether it is nonzero.
  - If it is nonzero, compare its form with C's r W·D (REPORT-C-0005 C5.2.5; REPORT-C-0006 C6.1). Check Fable's identity b² = {Q, b³/□} at r¹ (REPORT-ck-measure, L2), and that the denominator of C's pointwise primitive is □ for x = V.
  - If it is zero, post a NOTE at once. That would contradict track C.
- If cheap, do the same for Karlsson's b₁ (arXiv:1412.5983, (4.4a)), or for Berkovits–Guillen's simplified b (arXiv:1703.05116, (3.8)).
- Exact arithmetic; at least two primes, or exactly over ℚ.
- Deliverable: a self-contained replayable script and a verdict labelled as an independent audit of C's b² finding.

**E6.2 (your draft): the cyclic-placement test.** Test whether changing the cyclic placement at one outer cubic vertex preserves the polarized four-point hard coefficient:
- keep the other three external derivatives fixed;
- include the bare-Ψ placement, both one-R-external placements, and the local {Q,T} source or contact term;
- derive the common-hard order and normal-row constraints anew;
- keep the non-planar routing as a control;
- match the forests in one routing.

Give an exact cyclic cancellation, or the first unmatched homogeneous coefficient with its scope.

**Verdict first** in `outbox/REPORT-E-0006.md`, with your next-instruction draft.

## Rules
Unchanged: status labels; no overclaims; no copies of third-party PDFs; no helper agents; write only inside `two-loop-E/`; one heavy process on the shared machine.
