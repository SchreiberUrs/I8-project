# S3 complete (controller note, 25 Nov 2026, 12:02Z)

- All 6720 of 6720 units completed; 967,680 canonical placements; 625.9 CPU-hours (collect.txt); 0 worker errors.
- The record process's final rename of its temporary folder failed (Windows/Dropbox permission), so STATE.json says "failed". The results themselves were complete. The controller moved `s3-results-r1j9wxd7/` to `results/` unchanged and verified it with `sha256sum -c SHA256SUMS` (18 of 18 OK).
- `s3_result.json`: SHA256 9beaf6b80716324e283696a95e49efb1d59cd4374496b1645bd1646231b2ad4e (matches s3_result.sha256).
- `i8theta-OUT.tar.gz` (a2f4997f…1a10) copied to `strategy/agent-B/stages/` for the readout (POST-S3-PLAN step 1).
- The controller has not opened readout.txt or s3_result.json; B does the pre-registered readout.
