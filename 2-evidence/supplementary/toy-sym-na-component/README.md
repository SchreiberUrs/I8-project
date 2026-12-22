# Replay guide

The verdict and proof are in TOYSYM-NA-COMPONENT.md. The result is **no obstruction separator in this extremal component test**, with cyclic upper dimension 2, attachment rank 2, and annihilator dimension 24. The lower source is identically zero. This is not a nontrivial lower/upper cancellation or a full component obstruction-class computation.

Use Python 3.11 or later; no third-party packages are required:

    python -B replay.py core
    python -B replay.py physical
    python -B replay.py cold

The driver first verifies every script against certificates.json, rebuilds the selected receipts, and verifies all receipt hashes. The cold mode rebuilds everything. It needs no network, no public I8 file and no previous-task code. The input manifest is provenance, not a runtime dependency.

Files:

- scripts/symbols.py: five-minor symbols, two cyclic uppers and direct polynomial attachment.
- scripts/spaces.py: complete global scalar upper spaces, positivity, cyclic characters, Pluecker reduction, attachment matrices, all rational annihilators and exact rank certificates.
- scripts/census.py: source exclusion by arity, degree and component weight.
- scripts/component.py: ordinary 16-state multiplets, free kinetic pairing, graded state sewing and transverse Ward reads.
- scripts/cubic_control.py: calibration against the ordinary three-gluon vertex.
- scripts/component_controls.py: actual state-sum identity, Clifford algebra, soft spinor and physical reconstruction of attachment columns.
- scripts/regularity.py: two-direction null conserving frames, 119 channel slopes, colour incidence and soft-root controls.
- scripts/soft_chart.py: a regular full-momentum family at a zero longitudinal leg.
- scripts/linear.py: small exact linear-algebra helpers.
- results/: complete rational receipts, including both attachment matrices and all annihilators.
- inputs.json: hashes of the public read-only comparison files and previous convention report.
- sources.json: verified primary-reference metadata and exact use.
- handoffs/: final handoff with Strategy reflection.
- certificates.json: deterministic script and result hashes checked by replay.py.
- SHA256SUMS: package-content manifest.
- TOYSYM-NA-COMPONENT-replay.zip: portable copy of this report and its replay materials; excludes scratch and itself.

The general polynomial-extension, pole-cancellation and outgoing soft-root arguments are written proofs. The finite scripts verify their dimensional calculations, regular fixtures, component normalizations and exact linear algebra. A finite sample is not presented as a replacement for those proofs.

No pure-spinor computation is used. No helper agents were used. The public I8 folder remained read-only. No third-party PDF is included.

