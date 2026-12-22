# Final handoff

UTC: 2026-11-17T23:18:13.774774+00:00
Started: 2026-11-17 22:39:06 UTC. Finished within the first two-hour handoff interval.

## Status

The requested seven/eight-leg extremal component pipeline has been run. Report: TOYSYM-NA-COMPONENT.md, verdict first.

- Raw scalar upper 21; positive marked upper 14; soft-root rank 12; cyclic upper 2.
- Complete residue polynomial coordinates: 231 quadrics minus 35 Pluecker relations = 196; anti-cyclic subspace 26.
- Classical cubic attachment rank 2; 24 exact rational annihilators, all with zero source pairing.
- Marked attachment rank 14. Combined residue/root target 208, rank 14, 194 exact annihilators.
- Projected lower source identically zero by component ceiling, all-direction pole cancellation, and arity census. Unique solution in the cyclic extremal upper: T=0.
- No order-three obstruction separator appeared.

## Verification

Cold replay passed with all script/result SHA-256 checks. It rebuilds all matrices and component receipts from standard-library Python.

Physical controls: 192 ordinary three-gluon calibrations (96 nonzero, common factor 2); 192 explicit graded internal-state sewing identities; 96 slope-cancelled Ward reads; both attachment columns reconstructed from physical reads; 800 Clifford anticommutators; regular zero-longitudinal-leg chart with 56 nonzero masses; three two-direction null conserving families, each with 119 nonzero channel slopes and 7021 nonzero root-separation minors. All values are exact.

The component calculation uses only the ordinary sixteen-state SYM multiplet and Yang-Mills cubic. No pure-spinor presentation, previous cohomology certificate or previous-task Python code enters. Public files were read only. No helpers were used. No third-party PDFs are packaged.

## Strategy reflection

Adapting the weight ceiling before constructing a large ansatz exposed the decisive structural difference from 11D: the order-one five-leg extremal daughter has negative transverse polynomial degree. The mixed lower source therefore vanishes in the chosen read. Building the global upper and calibrating the cubic independently was still useful: it verifies the requested pipeline without assuming that string completion supplies the answer. The result must remain labelled a zero-source control. It does not close the outstanding nontrivial off-plane positive-control question in the public paper.

## Continuation

No requested work remains in this scope. If a stronger control is later requested, choose a component projection or order/arity with a demonstrably nonzero lower source before investing in a larger upper-space computation. Do not infer full component obstruction-class vanishing from this report. Public release promotion and independent audit are not performed here.
