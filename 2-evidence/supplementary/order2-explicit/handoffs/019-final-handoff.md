# Final handoff — certified normalization; work stopped

UTC: 2026-11-18T18:45:21.914646+00:00. This handoff supersedes all progress-status statements in earlier handoffs. The controller's closing scope is complete, well before the 2026-11-19 00:21:33 UTC cutoff. No further calculations are queued. No helper agents were used; all writes stayed in work/order2-explicit/, and the public I8 folder remained read-only.

## Verdict and deliverables

ORDER2-EXPLICIT.md is final, verdict first, with coefficient/frame tables, all 26 quartic primitive coefficients, proof scope, and replay scripts. N1 and N2 are certified in the specified leading cubic representative: factor54; literal Z coefficient -1/98304; r=1/108; u=i/1327104; hook429 read9736i/8019; hook4290 read-53392i/891. The physical normalization is unit I8=tr_V(R^4)-(tr_V R^2)^2/4, t0=-i/8,c0=i/8, with ordinary commuting spinor monomials. The exact frame and selected hook coordinates are stated in the report.

The final FrhoDrho certificate has dimension/rank218 and determinant119854776 modulo2147483629. All12 fields pass all128 exact comparisons (1536 total), with47,524 independently replayed minor entries. The largest field's11,649,854 source terms and3,498,273 lift terms pass the complete saved polynomial identities. The validated batched Dv reconstruction changed arithmetic assembly only; it was crosschecked against the legacy complete verifier and duplicate/cancellation cases. No fitted coefficient was changed.

All six source sectors, all three first lifts, both absent sectors and the202-dimensional quartic compatibility/closure gates passed. The final fermionic audit recomputed the comparisons and checked292 hashes. certify_unit_anomaly_normalization.py passed and issued UNIVERSAL_LEADING_UNIT_ANOMALY_NORMALIZATION_CERTIFIED. The final completion audit passed, checking1004 files and21260773849 bytes of dependencies.

N3: the nonzero order-one W_A W_B nabla-W_C example (seed100084) is physically scaled and audited. It supplies88 Clifford coordinates of H,1640 four-form residual coefficients and5472 Bianchi-inferred seven-form coefficients, with K=0. Selected reads: H_E2(identity)=477992125567/73635960006; b14[E026 s9 s31]=4180172i/4403889; b17[E023456 s9 s29]=64i. Eight joint-inverse blocks recover H,K. The four-form residual was differentiated directly; the seven-form residual is inferred from Bianchi compatibility and character vanishing.

## Explicitly open, per controller

Direct h61/h52 differentiation of the seven-form residual and an intrinsic order-two dimension-one mixed-torsion example were not attempted after the closing instruction and remain open. They are not remaining gates for the certified leading normalization. N4 provides a primary-source convention map and structural comparison, without claiming a numerical match unavailable from those references. The original exporter was not recovered: historical diagnosis relies on released excerpts, while the numerical factor54 has an independent exact proof.

## Final audit and recovery trail

Authoritative files: results/certified-unit-anomaly-normalization.json; results/certified-source-transport-FrhoDrho.json; results/certified-quartic-anomaly-transport.json; results/certified-dimension-one-unit-anomaly-100084.json; results/order2-completion-audit.json. Report SHA256: dfa5194be562c9635aaadda410db682686b617d9524d6811fa0b4f8bd948d7cc.

The final report generator initially expected a determinant field absent from the older FDFDF certificate. Its fallback now derives the determinant2069021817 from that certificate's hashed matrix and88 selected rows, verifies full rank, and prints it. This was a report-format/schema repair, not a changed source result. Failed wrapper logs/receipts remain in results/finalization-format-recovery/. The successful direct finalize_order2_report and audit_order2_completion receipts supersede that wrapper failure; no redundant complete rerun was needed.

The18:12 process interruption, recovery, and two-heavy-process limit cutover are documented in handoff018 and results/recovery-20261118-1812/. From the controller cutover onward there were at most two heavy processes; after the pinned verifier finished, the remaining fields used one component worker. No optional calculation or broad exploratory inventory refresh was started. The previously observed external changes to public main.tex/PDF are documented;166/168 original public hashes remained unchanged and frozen mathematical inputs were retained.

Replay: python -B replay/run.py replay/replay_final_certificates.py. REPLAY.md provides individual commands and the optional full quartic-entry reconstruction. Do not restart the old rank201 quartic searches: the final202-dimensional certificate supersedes them. All failed/intermediate fits and earlier conditional reports remain as history.

## Strategy reflection

The decisive improvement was separating incomplete sampling from mathematical failure, then closing each invariant-space coverage gate with fixed coefficients and independent exact replays. The last source certificate benefited from small separating weight fixtures plus a pinned larger field. Once the controller narrowed the scope, finishing those gates and auditing their dependencies was sufficient; additional differentiation and order-two examples would have delayed a reviewable answer without strengthening the requested leading-normalization certificate. The final report keeps the direct and inferred dimension-one evidence distinct.

## Stop state

Required work within the controller's final scope is complete. This is the final handoff; no further optional work is authorized in this run.
