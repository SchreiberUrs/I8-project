# FINDING-001: work units do not have 144 placements each (144 is the mean)

**Severity:** should fix (a factual error in the description of the fixture and in a cost forecast; nothing in the proof depends on it).

**Location.**
- Note, `src/sec-objects.tex` line 16 (§2.2 "The loop rows"): "grouped into 6,720 work units of 144 placements".
- Note, `src/sec-trust.tex` line 32 (§6, rerun table, row (d)): "so 144 placements take about 1.3–1.7 min per unit".
- The source, sealed `work/proof-over-Q/PROOF-S3.md` (79a5f60e…) §3 row (d): "A unit has 144 placements". The note inherits the slip.

**What is wrong.** A work unit is a chunk of at most `CHUNK = 480` *ordered* placements before the canonical filter (`package-v1.1/i8theta.py` line 37, `placements()` lines 157–160). The number of canonical placements per unit therefore varies between 0 and 480; 144 is only the average (967,680 / 6,720).

**Evidence (checked, S3 auditor).** Parsing the 6,720 `s3 unit …: n canonical placements` lines of the p₂ worker logs (`work/s3-run-p2/results/worker_0*.log`, in the planned evidence):
- 6,720 units, total 967,680 placements, min 0, max 480, mean 144.0;
- 3,072 units are empty; the most common nonempty sizes are 480 (736 units), 240 (640), 288 (334);
- time per unit at p₂ (orientation 2 only, five workers): mean 91.8 s, max 619.9 s.

The note itself contains two numbers that contradict "144 per unit": two units = 708 placements (§2.1, from the package README "Version 1.1") and five units = 960 placements (§6 T1 item 7, placement-check). With 144 per unit these would be 288 and 720.

**Suggested fix.**
- §2.2: "grouped into 6,720 work units (chunks of at most 480 ordered placements; 0 to 480 canonical placements each, 144 on average; 3,072 units are empty)" *(checked: worker logs)*.
- §6 row (d): "0.53–0.72 s per placement for both orientations on all rows (package README benchmark), so about 1.3–1.7 min for a unit of average size (144 placements) and up to about 4–6 min for a full unit of 480" *(forecast)*.
- The controller may wish to record the PROOF-S3 §3(d) slip with the other one already noted (FOLLOWUP-001 item 3).
