# Handoff 1 — audit G3b (paper 3: detector, B9.3 component, price, four-particle test)

Written by the G3b auditor (Claude), 20 Nov 2026 07:10Z (start 06:36Z).

## Done
- Read BRIEF, REPORT-A-0012/-0013/-0014/-0015, NOTES A-0012-20..25, A-0013-2/-6/-10/-12/-14, NOTE-A-0015-1,
  REPORT-B-0008, REPORT-B-0009 (B9.3), NOTES B-0009-31/-34/-38/-39, REPORT-B-0010 + NOTE-B-0010-6/-8 (read-only),
  strategy audit P2, G2 §4.2, TWO-LOOP-PROOFS S3 measurement section, paper-3 sources (snapshot + SHA-256 in snapshot/).
- Own scripts in scripts/, outputs in out/ (all exact; each run < 45 s on the device VM; background jobs get killed):
  g3b_point.py (A12/B9 rank-five upper: all claims reproduced incl. 508 masses, histogram identical),
  g3b_linalg.py (A12 row, B8 F == P2 projector, B9 coset + pivot-free variant, D0 factorisation; toy models),
  g3b_spin3.py (weight -2 of zonal spin-l: nonzero even l with binomial, ZERO for odd l; reflection; angular multipliers),
  g3b_clifford.py (11D Majorana gammas; A13 fixtures: ranks 16, diagonal 32, isotropic, Spin(3) commutes; Fock lemma n<=6),
  g3b_gram_filter.py (NOTE-A-0013-6 table reproduced exactly), g3b_arith.py (all quoted counts/prices reproduced).
- Hashes: A12 manifest (234 + 8 external, archive copies) all match; A13 manifest 187 files: only ../PROTOCOL.md drifted
  (A0013_verify.py check therefore aborts); A0015_verify.py check passes (22 hashes, B4 79/79).

## Findings so far (to go into AUDIT-paper3-g3b.md)
- G3b.1 (b): linear algebra exact; upper point verified; A12 = P2's transposed-tree construction with A12's own lower design;
  B8's F is exactly P2's projector row in observation coordinates. Paper text wrong: "at a single rational rank-five point"
  (only the UPPER is at one point), "constructed exactly" (rows specified, not materialised).
- G3b.2 (b): B9.3 correct on reflection-invariant cochains (as NOTE-34 says). D0 is blind to odd transverse spins, so
  "(f s9 R) D0 = f s9" is NOT an identity on all plane cochains (A13.3, B10.0 wording). Harmless for the quantum read because
  D0 is invariant under the combined reflection g (rotation by pi about the boost axis, g in SO(11)) and B_perp is g-invariant
  in S3 (O(2) normal averaging); state the scope. Independence from B9.2: verified; coset formula itself needs B9.2.
- G3b.3 (b): structural claims verified (Ward screen holds for S3's B_perp; Gram filter recount exact; reordered row valid).
  Prices are extrapolated estimates under stated algorithms; only memory figures and rank bounds are hard bounds (for the
  specified complete calibrations). 7.7e29 excludes classical calibration (dense 1.1e43).
- G3b.4 (a): verified; joint-kernel "dimension 1" in A's receipts is inferred from ranks via the Chevalley/Fock lemma.

## Next
Write AUDIT-paper3-g3b.md (verdict table, findings, Old/New with verbatim check script, sec:shortcut text, replay, hashes).
