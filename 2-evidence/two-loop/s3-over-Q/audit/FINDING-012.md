# FINDING-012: placement-check's "5 random second-prime work units" — two of them are empty

**Severity:** minor (no overstatement of the proof; an overstatement of the size of one independent check).

**Location.** Note §6 T1 item 7 (`src/sec-trust.tex` l. 12): "with production on 5 random second-prime work units (960 placements, all 1,310 stored orientation-2 entries)"; §6 T2 (l. 16): "Placement-check's five units at p₂ … also recompute production units"; CLAIMS `open-S3-T1` ("202 placements and 5 units") and `T2-S3-collections` audit_status.

**Evidence (reported → read by me).** `work/placement-check/outbox/REPORT-placement-check.md` l. 3: "Three production units contained 960 canonical placements in total. The other two were empty. All 1,310 stored orientation-2 unit entries matched at 67108837." (1,310 = 5 × 262 rows.) With 3,072 of the 6,720 units empty (FINDING-001), an empty unit matches trivially.

**Suggested fix.** "… and with production on 5 random second-prime work units, three nonempty (960 placements) and two empty (all 1,310 stored orientation-2 entries)".
