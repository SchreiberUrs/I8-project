# Controller notes for the final version of PROOF-S3 (27 Nov 2026)

The draft `PROOF-S3-DRAFT.md` (f5829f79…) stays sealed as written. The final version should add the following.

1. **L7, exchange law: independently verified.**
   - Source: audit-parent `work/audit-parent/outbox/VERIFY-exchange.md`, 0b0437c6b7a7075d7f9b8aedc458e4bae2980bb139db8652bfa737036674e315. Verdict: proved.
   - Checked: 6,912 canonical placements change representative under charged exchange, all in shape 355; independent evaluations of both orientations agree at three non-package primes.
2. **T1, computational trust base: strengthened by an independent second implementation.**
   - Source: placement-check `work/placement-check/outbox/REPORT-placement-check.md`, c0c82ecbcce181b092c38a156b38b178e095e17cb4510a13028a7f47baddeabe. Conventions were sealed before the first comparison (2909a0b1…), with zero convention changes after it.
   - Exact rational evaluator written from the specification, blind to the package's function bodies. It agrees with the package on all 202 random placements (40 per shape, plus two targeted shape-355 exchange partners): 211,696 entries at 67108837 and at the non-package prime 60000011.
   - It agrees with production: 5 randomly drawn second-prime work units (3 nonempty, 960 placements, all 1,310 stored orientation-2 entries).
   - Mutation tests catch each of four planted common-mode errors: an extra integration measure x_A, a dropped m_B!, a flipped chart sign, and |Jacobian|.
   - Scope (its own words): a finite sample, not an exhaustive verification of T1. Shared inputs remain the released fixture and the written normalization. One secondary source (REPORT-exchange §1) supplied the explicit charged labels.
3. **Still to fill:** ⟨P3⟩, ⟨P4⟩ and ⟨RUN⟩, as in the draft.
