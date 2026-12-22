# Replaying the order-two coefficient audit

Distribute the independent report, public-core.zip, fww-polynomials.zip and the detached SHA-256 list together. Extract public-core.zip into an empty working directory. Keep the original archives. Some of the reviewed research scripts write receipts, intermediate polynomials or timing data below mirror/results. Use a fresh extraction for each independent replay that writes there.

## Environment

The audit used 64-bit Windows, Python 3.12.14, NumPy 2.3.5, python-flint 0.9.0, SymPy 1.14.0 and mpmath 1.3.0. In the instructions below, python refers to that interpreter or a clean environment with these packages installed. The original wrapper expects a runtime-local directory and constructs its own module path. The archive creates the directory. For the optional historical DF subprocess use an installation visible to the interpreter by default, or install dependencies in mirror/runtime-local. Some original scripts use Windows separators in serialized paths. Windows is the reference platform. All audit commands run serially. Keep Python assertions enabled.

```text
python -m pip install numpy==2.3.5 python-flint==0.9.0 sympy==1.14.0 mpmath==1.3.0
python -B audit-tools/replay_bundle.py manifest
python -B audit-tools/replay_bundle.py core
```

The core checks the on-shell jets in all nine first-lift and source minors and recomputes the differentiated FWW gauge patterns. It constructs the witness and unit map, computes independent Weyl characters and Koszul characters, evaluates all detector columns, reconstructs the FWW matrix over the rationals, checks the three first-lift minors and all six source minors against their exact data, tests the quartic system and reconstructs the component reads. The summary at each step identifies which comparisons ran. The input schema for a stored scalar is a list of exterior indices, commuting spinor indices and a rational coefficient. It stores twelve times the reduced scalar.

## Expanding the checks

Run these commands from an extracted copy. The quartic entry check and source check can each take several minutes. The optional first-basis replays, especially DF, can take longer. The first-bases and source-bases commands accept a single sector (first) or verifier stem (source) after the command. The quartic source command accepts one or more selected fixture indices.

```text
python -B audit-tools/replay_bundle.py ward
python -B audit-tools/replay_bundle.py quartic-entries
python -B audit-tools/replay_bundle.py quartic-sources
python -B audit-tools/replay_bundle.py source-bases
python -B audit-tools/replay_bundle.py first-bases
python -B audit-tools/replay_bundle.py first-sources
python -B audit-tools/replay_bundle.py parameter-inputs
python -B audit-tools/replay_bundle.py parameter-entries
python -B audit-tools/replay_bundle.py hook-chain
python -B audit-tools/replay_bundle.py theta-slice
python -B audit-tools/replay_bundle.py dimension-chain
python -B audit-tools/replay_bundle.py dimension-one
```

The hook-chain mode recomputes the seed-83001 source and projection from the cochain. The theta-slice mode reconstructs two nonzero exterior degree-four slices directly from the dimension-one Weyl tensors and all 97 candidate terms. The first-sources mode evaluates every selected first-lift vector directly from the literal tensor. The parameter-entries mode reevaluates the 223 retained domain patterns. The dimension-chain mode evaluates the saved odd-coordinate descent before the body equations, both on and off the spinor cone.

To verify both complete polynomial lifts on each of the four FWW fields, unpack the second archive into the extracted core and run the four-field calculation. Supply the location of the second ZIP as the last argument to unpack-fww. This verifies decompressed SHA-256 values against the immutable original catalog.

```text
python -B audit-tools/replay_bundle.py unpack-fww ../fww-polynomials.zip
python -B audit-tools/replay_bundle.py fww-lifts
```

The audit reconstructs the two torsion equations polynomialwise, including the second boundary, and evaluates the literal 19-term ordered double variation at an off-cone spinor pair for each field. The FWW rank and rational point tests in the core use the small archived four-field tensor list independently of this expanded run.

The other sectors' expanded intermediate polynomials have detached content hashes. Their separating matrices, field descriptions, rational scalars, gauge evaluations and zero rows are in the core. To reconstruct a scalar from the field rules, list the separating seeds, display an individual calculation, then run it in a writable copy. The inverse uses one worker. Individual jobs can require several GB of disk and memory. The seed sampler, field operators, inverse routines and gauge-pattern definitions are supplied. The regenerated rational scalar is compared coefficientwise with the immutable data under its original label. The default certificate replay does not regenerate the large fields.

```text
python -B audit-tools/rebuild_source.py rho2DF
python -B audit-tools/rebuild_source.py rho2DF 109002000 --plan
python -B audit-tools/rebuild_source.py rho2DF 109002000
```

The six source names are FWW, FWDF, FDFDF, rho2W, rho2DF and FrhoDrho. The original gauge point evaluators are full_gauge_points.py, full_gauge_fermion_points.py and full_gauge_fermion_points_general.py, used with the same sector-specific fixture adapters as the source calculation. The original report, its conventions and the released appendix text are also supplied. The public input manifest identifies the published lower-descent files. Published copies of the three files that differ from the working replay are under published. The remaining 79 are byte-identical to mirror/replay/lower_descent.

## Reading the hashes

contents-sha256.json covers every other file in the core archive. reviewed-sha256.json covers the original review tree enumerated for the audit, using relative paths and [SHA-256, byte length]. It identifies the expanded data and superseded runs kept private. public-input-sha256.json records the published appendix and lower-descent files with the same schema. Scientific comparisons use exact coefficients, field indices and determinants. Fresh historical receipts can contain different elapsed times. The original 1,004-member completion replay requires the private closure and is documented in the independent report.
