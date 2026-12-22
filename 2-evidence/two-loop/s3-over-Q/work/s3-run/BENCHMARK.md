# S3 notebook benchmark

22 November 2026, 18:03–18:15 Dubai time. Package version 1.0 ran from the Ubuntu home directory under WSL 2.

| Measurement | Result |
| --- | --- |
| Duration | 12 minutes |
| Benchmark workers | 9 of 12 logical threads |
| Recommended full-run workers | 9 under the measured WSL memory conditions |
| Available WSL memory at launch | 6.9 GB |
| Reported peak memory per worker | 0.15 GB |
| Throughput in the final six minutes | 4.43 placements per second |
| Full-run wall-time forecast | 61 hours |
| Full-run planning range | About 59–75 hours |
| Verified benchmark work retained | 2 of 6,720 units, with 432 saved placements |

The planning range extrapolates the lowest and highest rolling throughput readings from minute 6 through minute 12, 3.59 and 4.56 placements per second, to all 967,680 placements. Both bounds are rounded to the nearest hour.

### Machine state

- AC power was detected at the start and finish. The Windows power plan was Balanced at both checks. Automatic sleep on AC was disabled, and closing the lid was configured to sleep.
- Before launch, three Windows CPU samples were 34%, 83%, and 60%, averaging 59%. No individual process sustained 75% of a logical thread in two of those samples.
- The worker count reserved two threads for the observed Windows load. The package memory allowance of 0.6 GB per worker plus 1.0 GB for the system further limited the worker count to 9, leaving three logical threads free.

### Benchmark output

    Command: python3 run_all.py --benchmark --workers 9
    FORECAST for the full S3 (967,680 placements): 61 hours of wall time with this setting
    peak memory per worker: 0.15 GB

The benchmark exited successfully. All nine worker logs were checked for errors, and no S3 worker processes remained. The full run is awaiting the owner's explicit go.
