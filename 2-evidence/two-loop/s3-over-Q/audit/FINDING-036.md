# FINDING-036: the L7 control replay `orientation/check_exchange.py` cannot run from the release: it imports `check_orientation.py`, which is not planned

**Severity:** minor. L7 is *proved* and verified by audit-parent, and this script is the supplementary *checked* control of REPORT-exchange. The issue predates session 3, and passes 1–2 missed it. It is the same kind of gap that FINDING-025 found for `check_calibration.py`.

**Location.** Planned file `work/orientation/check_exchange.py` l. 9–11:

    sys.path.insert(0, str(HERE))
    from check_normalization import det, order_sign
    from check_orientation import npy_values

`work/orientation/outbox/REPORT-exchange.md` l. 71 (*checked*: "A separate exact replay evaluated the source sorter on all 40 valid colorings of each shape and both generators …, 320 generator/coloring combinations") names `check_exchange.py` as its replay. Note §5 (L7) cites REPORT-exchange, and the s3-over-Q README says that `work/orientation/` holds "the reports …, their COMMIT seals and replay code".

**Checked (S3 auditor, third pass).**
- On a copy of the planned evidence, `python3 -I -B check_exchange.py` fails with `ModuleNotFoundError: No module named 'check_orientation'`.
- `check_orientation.py` exists in the workspace (`work/orientation/`, 131 lines, not a blind area). I added it to a scratch copy (VM `/tmp`, not the release). The script then runs, exit 0: 80 + 40 + 40 + 80 + 80 = 320 generator/coloring checks, the nonzero 355 representative with D = −243 and its canonical partner with D = +243, "All exact controls passed". This matches the report's l. 71.
- `check_exchange.py` uses only `npy_values` from it. But `check_orientation.py` itself also globs `strategy/agent-B/stages/pi1/rows_*.json` (l. 112). That path is not in the blind list, but the controller should scan it before the file is published.

**Suggested fix.** Add `work/orientation/check_orientation.py` to the plan, after the controller's scan. Then add `check_exchange.py` to the note's list of replays that run from the release (§3.3 closing paragraph, or §5 L7), and to the README. If the file cannot be released, say in the README that `check_exchange.py` needs the unreleased `check_orientation.py`.
