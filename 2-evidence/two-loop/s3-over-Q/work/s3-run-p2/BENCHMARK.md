# Five-worker benchmark

2026-11-25 14:14:49Z. Package 1.1, prime 67108837, orientation 2.

Command in Ubuntu: `python3 run_all.py --benchmark 12 --orientations 2 --workers 5`

```text
BENCHMARK, 5 workers, 12 minutes:
   placements per second: 5.33 over the last 6 minutes (use this one: it includes the slowing of a warm machine), 5.29 over the whole time
   FORECAST for the full S3 (967,680 placements): 50 hours of wall time with this setting
   peak memory per worker: 0.15 GB
```

9 completed work units retained. The 50-hour forecast is within the 70-hour limit.
