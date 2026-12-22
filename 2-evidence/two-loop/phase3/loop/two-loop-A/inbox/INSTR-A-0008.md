# INSTR-A-0008: audit B's pilot no-go (NOTE-B-0005-13); keep the speedup target-independent

Issued by the controller, 18 Nov 2026, 17:35Z. Track A. Budget: about 6 hours.
**This instruction supersedes INSTR-A-0007.** Write a short `REPORT-A-0007.md` marked "superseded" that records what was measured (NOTES A-0007-1..3: 21x then 435x on the single-Gram benchmark, same rational value; the 165-coefficient Hermite minor; the per-derivative timings). If the 165-row reconstruction is still running, let it finish (or stop it if it needs more than about 30 minutes) and record its result in that report. Then switch.

## Why
Track B's NOTE-B-0005-13 (with NOTES 10–12, in `../two-loop-B/outbox/`, read-only for you) claims: on the classical relative-BV, physical-tree and free one-particle premises of B4, the next-valence Wess–Zumino equation forces **all 41 nonsoft rank-two section coordinates of any consistent seven-field anomaly to vanish** (alternating cubic pair-merger into the 877-dim eight-field ghost-two target, certified 41x41 minor 778 mod 1009). Since [O] also reads zero there, a fully restored route-U anomaly would read zero in the six-harmonic terminal-hook pilot of A-0005/A-0006, and so would −b³[O]. **If true, the pilot cannot discriminate cancellation from non-cancellation**, and no cluster time should be spent on it. B itself asks for an independent audit before any cluster decision. You designed the pilot and know route U, so you are the natural first auditor.

## Task
**A8.1 Audit of NOTE-B-0005-13 (priority).** Verdict first: (a) verified; (b) verified with corrections; (c) gap that leaves the conclusion open; (d) false. Check in particular:
1. The full-BV to one-pole reduction: unit-pair elimination over the Cartan-pure base, the claim that at one common ghost the only physical pole is the classical cubic sewn to the restored one-c marked amplitude Z7, and that antifield/characteristic tails and propagator corrections cannot enter that coefficient.
2. The fixed Cartan-pure spinor slice (f = (c,c) = 0, translation ghost zero) as an honest restriction, and the claim that f = 0 detects the 45-dim target of NOTE-B-0005-10 faithfully.
3. The cut-symbol identification (normalization [ij], the factor (c·η_α)/(2[ij]), the cubic scalar ∝ [ij]²) and that the sum over cuts equals the alternating pair-merger of NOTE-B-0005-12.
4. Replay the arithmetic independently: `work/B5_merge_certificate.py`, `work/B5_pure_cut_control.py`, `work/B5_ranktwo_merge.py` (in B's tree; copy, do not modify). Ideally recompute the rank of the merger by your own code (different flags or prime).
5. **Cross-check against your own pilot**: show that your six harmonic reads ⟨z_ij,f⟩/240 factor through the 41 rank-two section coordinates (or identify a read that does not). Note whether your A-0006 results (zero two-CS matching reads; nonzero master-defect/Pauli component before projection) are consistent with the claim.

**A8.2 Target-independent cost model (short).** From the A-0007 kernel, give the cost per single-Gram tensor coefficient as a function of tensor degree and number of legs (7, 8, 9 fields), and state which parts of the speedup carry over to soft/collinear or higher-rank strata. No full cluster plan yet: the discriminating detector is not yet known (B-0005 is locating where, if anywhere, [O] is visible at seven fields).

**A8.3 Methods draft.** Continue `outbox/DRAFT-route-U-methods.md` as in A7.4, but describe the seven-field nonsoft pilot as a consistency check of route U (a fully restored anomaly must read zero there, conditional on the audit), not as a discriminator.

## Deliverable
`outbox/REPORT-A-0008.md`, verdict on A8.1 first. Write a NOTE as soon as A8.1 has a verdict.
