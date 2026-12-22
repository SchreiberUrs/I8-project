# Final handoff: torsion-class

Time: 2026-11-17 22:17:16 UTC (Dubai date: 18 November 2026).
Status: requested research outcome completed; TORSION-CLASS.md gives **(a) rigidity proved**.

## Result

For the flat natural homogeneous I8-type constitutive laws of the brief, every first-order law is naturally equivalent modulo beta squared to the standard law with the same source coefficient. Allowing that coefficient to vary gives one line; fixing the source to beta X8 fixes the coefficient to one.

T1 uses the released action-free flatness-to-component construction and checks potential changes using ordinary local characteristic cohomology.

T2 extends R5 to nonvariational coderivations by a tangent copy with one marked leg. At the first remaining valence, contraction with the classical BV pairing identifies coderivations with functionals linear in that copy. The free differential intertwines this identification. R5 primitives can be projected to mark degree one. The rooted Ward and shift arguments then give the standard component line.

T3 is a separate natural proof. The complete free field-number complexes have dimensions and ranks:

* N=2: 14 -> 17 -> 18, ranks 8 and 9.
* N=3: 31 -> 101 -> 195, ranks 27 and 73.
* N=4: 0 -> 26 -> 202, outgoing rank 26.

The only possible cubic class is detected by the standard nonzero quartet. A component-trivial homogeneous difference therefore has zero cubic class. Natural six-form redefinitions remove the lower terms, and quartic injectivity removes the last term of h_(1,6). The membrane module then makes g_(0,4) exact; Howe--Tsimpis's natural G_(0,4)=0 reconstruction finishes the geometry. Any remaining natural closed seven-form shift is an allowed flux redefinition.

T4: Soueres--Tsimpis (4.15) is ordinary BV trivial by an explicit Euler-plus-divergence identity. The separately proposed tr R^4 and (tr R^2)^2 natural Bianchi completions are obstructed already in the lowest seven-form equation. An exact pure-spinor fixture gives traces 576 and 2304, forcing the standard ratio b=-a/4. The report distinguishes this Bianchi statement from an arbitrary abstract Weil primitive.

## Certificates and replay

All arithmetic ranks are witnessed by nonzero minors modulo the prime 2147483629. The incoming/outgoing minors are:

* quadratic: 1421011723 and 759310035;
* cubic: 2098416655 and 1479119461;
* quartic outgoing: 2124886972; quartic domain: 2013904582.

Saved patterns span every central sector by comparison with independent exact character bounds. Only the needed incoming images are generated; no fictitious complete incoming matrix is claimed. Outgoing target bases are not needed for the positive-rank witnesses.

Every saved tensor evaluation has been recomputed successfully by:

    python -B scripts/replay_rank_witnesses.py --tensors

The final result is certificates/rank-replay.json. Its maximum contraction bound is 34022966630400; the additional finite-sum/projection factor 528 stays below signed int64.

check_complex_coordinates.py recovers incoming coordinates in the central bases and checks evaluated B*A=0. verify_free_superalgebra.py separately proves the universal free differential identity with all symmetric spinor coefficients retained: D=12Q satisfies D_s^2=-144(s C Gamma^a s) partial_a. The tested input jet modules are irreducible, so the full-spinor linear identity checks promote by equivariance.

Character counts and structural/source controls also passed. Script syntax, JSON parsing, UTF-8 report encoding, and verdict placement were checked. All known calculation sessions from this task have finished.

## Scope and review priorities

The proof does not compute or assert vanishing of the full nonlinear H_F^(1,6), does not assert dim H_F^(0,4)(phys)=1 for arbitrary four-form classes, and does not settle the second-order geometric converse. The 45 -> 144 -> 415 full nonlinear matrix and 422 -> 2247 -> 9256 fallback were not required.

The two analytical bridges worth focusing on in review are the marked-leg R5 argument and detection of the cubic graded line by the standard quartet. Both are written out in TORSION-CLASS.md. The T1 potential-equivalence argument explicitly uses the ordinary local characteristic-cohomology bound and does not claim a natural primitive. The natural primitive is obtained separately in T3.

No source-normalized cubic descent formula flagged by the release was used; only standard existence, its nonzero quartet, and the released nonzero lowest-slot ranks enter.

## Provenance and constraints

All work is in work/torsion-class. Public I8 and work/first-order were read-only. No helper agents were used. certificates/input-integrity.json confirms all 37 local inputs still match their recorded hashes and there are no PDFs in this task folder. SOURCES.md and input-manifest.json record literature URLs and SHA-256 values; additional PDFs were handled in memory only.

No error affecting a released mathematical claim was found. Earlier notes are retained as a work trail and explicitly marked as superseded where they describe pending ranks.

## Strategy reflection

The useful change of strategy was to avoid constructing the entire nonlinear differential. Field number split the 144-dimensional middle space into 17, 101 and 26. Exact positive-rank witnesses then reduced natural injectivity to one cubic line, whose nonzero component read follows from standard existence and the low-degree Bianchi equations. This also avoided relying on an explicit source-normalized cubic representative.

An incomplete F*DW basis initially reflected insufficient plane-wave fixtures, not cohomology. A second exact Lorentz rotation resolved it. Requiring nonzero minors plus character bounds, and never interpreting sampled zeros as universal identities, kept that sampling issue separate from the mathematical verdict. The full-spinor superalgebra and the independent coordinate checks supplied the complementary identity checks.
