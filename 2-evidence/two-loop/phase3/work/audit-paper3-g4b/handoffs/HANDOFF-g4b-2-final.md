# G4b audit handoff 2 — final (device time 2026-11-20 07:21Z)

Deliverable written: `AUDIT-paper3-g4b.md` (verdict table first; findings; proposed text N1-N3 + 11 bib entries; 16 Old/New pairs; corrections C1-C13; scope; replay; hashes).

Verdicts: G4b.1 (b), G4b.2 (b), G4b.3 (b), G4b.4 (b); G4b.5 text proposed. No error affecting a released claim.

Verification done at 07:20Z:
- `scripts/check_oldnew.py snapshot/paper3-src ../paper3/src` -> ALL OK (each Old exactly once in snapshot and live draft; live draft unchanged since snapshot). Output in `out/check_oldnew.txt`.
- Snapshot hashes re-verified (`sha256sum -c`), and all 16 script/output hashes listed in the report match the files.
- `scripts/ledger.py` reruns on the device with system Python: 65 checks, 0 mismatches.

Notes for whoever continues:
- REPORT-A-0021 was filed at 07:03:39Z (sha256 2f329a9a...), after the snapshot; it is NOT audited (forecast 8.33e15 worker-s). If adopted, update N3 Price paragraph and the A20 figures in ON3/ON11, and audit A21.
- `build/assemble.py` regenerates the report from `build/report_head.md` + `scripts/oldnew.py`; it was run in the cloud workspace and reads SNAPSHOT-sha256.txt from a container path (adjust the path to run on the device).
- Apply Old/New pairs after G3b/G4a edits and recheck with check_oldnew.py.
