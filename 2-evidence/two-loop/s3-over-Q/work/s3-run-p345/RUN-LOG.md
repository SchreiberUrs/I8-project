# Third-prime run 67108819

2026-11-26T18:34:52Z  Read the current CONTROLLER-GO.md, SHA256 e1b5c419c50147bb422d2a30e51903da1b92eb794ff27ac516830d7b9f4d431a, and ADDENDUM-05. Owner authorized prime 67108819, orientation 2, five workers after the four gate checks. Gate check pending. Waiting for the second-prime publication and verdict (a). Second-prime status running, 5006/6720 units. Preparing the gated launcher. Third-prime workers: 0.

2026-11-26T18:41:05Z  Published the gated launcher operator-s3p3.py, SHA256 3a6268a03f45a7b10381dcbcc6f8580a23dc4f565ded3aace32f830ca7c538e5. It is restricted to prime 67108819 and polls the predecessor every ten minutes. It checks STOP every five seconds or faster through launch and production. Second-prime scheduling was measured at SCHED_OTHER, nice 0, affinity CPUs 0–11, OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1, for all five workers and their parent.

2026-11-26T18:41:39Z  Installed the verified launcher in /home/us13/i8theta-s3p3. Setup and fixture checks (the actual production gate is pending):

    operator-s3p3.py: OK
    Gate-format tests: two eligible fixtures accepted and seven ineligible fixtures rejected.
    Isolated STOP fixture detected; independent dummy process group exited.
    Live predecessor PIDs: [859, 861, 867, 868, 869, 870, 871]
    3a6268a03f45a7b10381dcbcc6f8580a23dc4f565ded3aace32f830ca7c538e5  operator-s3p3.py

2026-11-26T18:42:07Z  Starting the waiting gate in its own detached tmux session. Ubuntu command for launch or resumption after STOP is removed or after a reboot:

```bash
set -euo pipefail
base=/home/us13/i8theta-s3p3
cd -- "$base"
printf '%s  operator-s3p3.py\n' '3a6268a03f45a7b10381dcbcc6f8580a23dc4f565ded3aace32f830ca7c538e5' | sha256sum --check --strict --status -
tmux -S "$base/tmp/tmux.sock" new-session -d -s i8-s3p3 -c "$base" 'exec python3 -Bu operator-s3p3.py'
tmux -S "$base/tmp/tmux.sock" display-message -p -t i8-s3p3 '#{pane_pid}'
```
Completed units in /home/us13/i8theta-s3p3/OUT-67108819-o2 are reused on resumption. One exclusive launcher lock protects that output directory.

2026-11-26T18:42:08Z  Gate pending. Second-prime status running, 5032/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

Waiting gate pane PID 6615. Windows WSL client PID 26636. Client command:

```powershell
wsl.exe --distribution Ubuntu --user us13 --cd /home/us13/i8theta-s3p3 --exec /usr/bin/tail --pid=6615 -s 10 -f /dev/null
```

2026-11-26T18:52:09Z  Gate pending. Second-prime status running, 5052/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T19:02:09Z  Gate pending. Second-prime status running, 5072/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T19:12:09Z  Gate pending. Second-prime status running, 5090/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T19:22:09Z  Gate pending. Second-prime status running, 5110/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T19:32:09Z  Gate pending. Second-prime status running, 5128/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T19:42:09Z  Gate pending. Second-prime status running, 5148/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T19:52:09Z  Gate pending. Second-prime status running, 5172/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T20:02:09Z  Gate pending. Second-prime status running, 5200/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T20:12:10Z  Gate pending. Second-prime status running, 5242/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T20:22:10Z  Gate pending. Second-prime status running, 5280/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T20:32:10Z  Gate pending. Second-prime status running, 5316/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T20:42:10Z  Gate pending. Second-prime status running, 5352/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T20:52:10Z  Gate pending. Second-prime status running, 5388/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T21:02:10Z  Gate pending. Second-prime status running, 5418/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T21:12:10Z  Gate pending. Second-prime status running, 5450/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T21:22:10Z  Gate pending. Second-prime status running, 5484/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T21:32:10Z  Gate pending. Second-prime status running, 5508/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T21:42:10Z  Gate pending. Second-prime status running, 5544/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T21:52:10Z  Gate pending. Second-prime status running, 5576/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T22:02:10Z  Gate pending. Second-prime status running, 5608/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T22:12:11Z  Gate pending. Second-prime status running, 5642/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T22:22:11Z  Gate pending. Second-prime status running, 5676/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T22:32:11Z  Gate pending. Second-prime status running, 5714/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T22:42:11Z  Gate pending. Second-prime status running, 5750/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T22:52:11Z  Gate pending. Second-prime status running, 5794/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T23:02:11Z  Gate pending. Second-prime status running, 5836/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T23:12:11Z  Gate pending. Second-prime status running, 5878/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T23:22:11Z  Gate pending. Second-prime status running, 5916/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T23:32:11Z  Gate pending. Second-prime status running, 5958/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T23:42:11Z  Gate pending. Second-prime status running, 6044/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-26T23:52:11Z  Gate pending. Second-prime status running, 6146/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-27T00:02:12Z  Gate pending. Second-prime status running, 6252/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-27T00:12:12Z  Gate pending. Second-prime status running, 6360/6720 units, 0 errors; matching PIDs [859, 861, 867, 868, 869, 870, 871]. Third-prime workers: 0.

2026-11-27T00:21:59.914970+00:00  Published and verified work/s3-run-p2/READOUT-67108837.txt, SHA256 6408b21dc7f53eb356ef56287a46c965f4d111b5ad032f17000609d9f360937c, from the completed package readout.

2026-11-27T00:21:59.950062+00:00  Published and verified work/s3-run-p2/READOUT-67108837.json, SHA256 ee73d3aa5de603381f64350e2af3b347db310f0eec03c6df4790c6f66ca9ac80, from the completed package readout.

2026-11-27T00:22:12Z  Gate pending. Second-prime status collecting, 6720/6720 units, 0 errors; matching PIDs [859]. Third-prime workers: 0.

2026-11-27T00:32:12Z  Gate passed. Archived collect/readout evidence follows.

    P2 status=done, units_completed=6720, total_units=6720, errors=0.
    s3: 6720 of 6720 units present; 967680 canonical placements; 171.3 CPU-hours
    Published files verified in work/s3-run-p2/results. s3_result.json SHA256 51f11d90b7380ed9e1a757524f4df9b828124789dfe93e37bed9d5682afc8db9
    shapes present: 166, 256, 346, 355, 445; orientations [2]; hypotheses tested: 16; prime 67108837
    ONE ORIENTATION ONLY: read as A = +X[2]/4. Right only if the sum of the two orientations lies in D(J) (see the readout of a run with both).
    eps -1  signs +166 +256 +346 +355 +445 : PASS, conditions satisfied 32 of 32; c = 22413303, b^3 = -c = 44695534 (mod p)
    Readout JSON: {"c": 22413303, "complete": true, "eps": -1, "orientation_relation": null, "orientations": [2], "package_version": "1.1", "passing_hypotheses": 1, "prime": 67108837, "signs": {"166": 1, "256": 1, "346": 1, "355": 1, "445": 1}, "what": "I8 readout"}
    Controller STOP absent. Second-prime operator, launcher and workers exited; matching PIDs: [].

2026-11-27T00:32:12Z  Verifying the sealed staging inventory before copying the package.

2026-11-27T00:32:12Z  In /mnt/c/Users/us13/Dropbox/nLab materials/I8-workspace/work/s3-run-p345/staging, ran nice -n 19 taskset -c 0 sha256sum -c '/mnt/c/Users/us13/Dropbox/nLab materials/I8-workspace/work/char0/outbox/PREP-staging-2.sha256'. Output: STAGING-INTEGRITY.txt.

2026-11-27T00:32:28Z  35 sealed package files verified on the Ubuntu copy. detector_67108819.npz 9cb86d9e5ace99899274820de4759fc702223573582a27ed52b2ee4e80275ff1; golden_67108819.json eda45106ca50bd13eb073fb26f83228fc194d756adfa4d09bedcef21b5e5bc1a.

2026-11-27T00:32:28Z  Running the package self-test at prime 67108819.

2026-11-27T00:32:28Z  In /home/us13/i8theta-s3p3/package-v1.1, ran python3 i8theta.py selftest. Output: SELFTEST-67108819.txt.

2026-11-27T00:34:27Z  package version 1.1, prime 67108819; SELFTEST PASSED. All copied sealed files verified again.

2026-11-27T00:34:27Z  Starting prime 67108819 in /home/us13/i8theta-s3p3/OUT-67108819-o2, orientation 2, five workers, nice 0, SCHED_OTHER. Thread limits {'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1', 'MKL_NUM_THREADS': '1'}.

2026-11-27T00:34:27Z  In /home/us13/i8theta-s3p3/package-v1.1, ran python3 run_all.py --orientations 2 --workers 5 --out /home/us13/i8theta-s3p3/OUT-67108819-o2. Output: RUN-OUTPUT.log.

2026-11-27T00:34:37Z  0/6720 units saved; 5 active workers. Worker errors: 0.

2026-11-27T00:35:33Z  0/6720 units saved; 5 active workers. 10.33 placements/s. 26.0 hours remaining. Worker errors: 0.

2026-11-27T00:45:25Z  30/6720 units saved; 5 active workers. 9.40 placements/s. 28.4 hours remaining. Worker errors: 0.

2026-11-27T00:55:16Z  60/6720 units saved; 5 active workers. 8.76 placements/s. 30.3 hours remaining. Worker errors: 0.

2026-11-27T01:05:08Z  90/6720 units saved; 5 active workers. 7.79 placements/s. 34.0 hours remaining. Worker errors: 0.

2026-11-27T01:15:00Z  122/6720 units saved; 5 active workers. 8.28 placements/s. 31.8 hours remaining. Worker errors: 0.

2026-11-27T01:24:52Z  154/6720 units saved; 5 active workers. 8.12 placements/s. 32.2 hours remaining. Worker errors: 0.

2026-11-27T01:34:44Z  187/6720 units saved; 5 active workers. 9.18 placements/s. 28.4 hours remaining. Worker errors: 0.

2026-11-27T01:44:36Z  237/6720 units saved; 5 active workers. 8.63 placements/s. 30.0 hours remaining. Worker errors: 0.

2026-11-27T01:54:28Z  270/6720 units saved; 5 active workers. 8.99 placements/s. 28.6 hours remaining. Worker errors: 0.

2026-11-27T02:04:20Z  302/6720 units saved; 5 active workers. 8.00 placements/s. 32.0 hours remaining. Worker errors: 0.

2026-11-27T02:14:12Z  342/6720 units saved; 5 active workers. 9.79 placements/s. 26.0 hours remaining. Worker errors: 0.

2026-11-27T02:24:03Z  390/6720 units saved; 5 active workers. 9.39 placements/s. 26.9 hours remaining. Worker errors: 0.

2026-11-27T02:33:55Z  449/6720 units saved; 5 active workers. 10.33 placements/s. 24.3 hours remaining. Worker errors: 0.

2026-11-27T02:43:47Z  496/6720 units saved; 5 active workers. 10.61 placements/s. 23.5 hours remaining. Worker errors: 0.

2026-11-27T02:53:39Z  542/6720 units saved; 5 active workers. 8.08 placements/s. 30.7 hours remaining. Worker errors: 0.

2026-11-27T03:03:30Z  599/6720 units saved; 5 active workers. 9.23 placements/s. 26.7 hours remaining. Worker errors: 0.

2026-11-27T03:13:22Z  657/6720 units saved; 5 active workers. 10.94 placements/s. 22.4 hours remaining. Worker errors: 0.

2026-11-27T03:23:14Z  720/6720 units saved; 5 active workers. 11.53 placements/s. 21.0 hours remaining. Worker errors: 0.

2026-11-27T03:33:05Z  780/6720 units saved; 5 active workers. 10.98 placements/s. 21.9 hours remaining. Worker errors: 0.

2026-11-27T03:42:57Z  844/6720 units saved; 5 active workers. 10.98 placements/s. 21.8 hours remaining. Worker errors: 0.

2026-11-27T03:52:49Z  929/6720 units saved; 5 active workers. 10.18 placements/s. 23.3 hours remaining. Worker errors: 0.

2026-11-27T04:02:41Z  971/6720 units saved; 5 active workers. 8.19 placements/s. 28.8 hours remaining. Worker errors: 0.

2026-11-27T04:12:33Z  994/6720 units saved; 5 active workers. 9.27 placements/s. 25.3 hours remaining. Worker errors: 0.

2026-11-27T04:22:25Z  1016/6720 units saved; 5 active workers. 7.96 placements/s. 29.3 hours remaining. Worker errors: 0.

2026-11-27T04:32:17Z  1035/6720 units saved; 5 active workers. 7.45 placements/s. 31.1 hours remaining. Worker errors: 0.

2026-11-27T04:42:08Z  1054/6720 units saved; 5 active workers. 8.26 placements/s. 27.9 hours remaining. Worker errors: 0.

2026-11-27T04:52:01Z  1073/6720 units saved; 5 active workers. 7.21 placements/s. 31.8 hours remaining. Worker errors: 0.

2026-11-27T05:01:52Z  1094/6720 units saved; 5 active workers. 9.36 placements/s. 24.3 hours remaining. Worker errors: 0.

2026-11-27T05:11:44Z  1119/6720 units saved; 5 active workers. 9.98 placements/s. 22.7 hours remaining. Worker errors: 0.

2026-11-27T05:21:36Z  1138/6720 units saved; 5 active workers. 7.77 placements/s. 28.9 hours remaining. Worker errors: 0.

2026-11-27T05:31:28Z  1162/6720 units saved; 5 active workers. 9.97 placements/s. 22.4 hours remaining. Worker errors: 0.

2026-11-27T05:41:19Z  1186/6720 units saved; 5 active workers. 8.94 placements/s. 24.8 hours remaining. Worker errors: 0.

2026-11-27T05:51:11Z  1208/6720 units saved; 5 active workers. 9.10 placements/s. 24.2 hours remaining. Worker errors: 0.

2026-11-27T06:01:03Z  1229/6720 units saved; 5 active workers. 9.47 placements/s. 23.1 hours remaining. Worker errors: 0.

2026-11-27T06:10:55Z  1253/6720 units saved; 5 active workers. 8.61 placements/s. 25.2 hours remaining. Worker errors: 0.

2026-11-27T06:20:46Z  1270/6720 units saved; 5 active workers. 8.57 placements/s. 25.2 hours remaining. Worker errors: 0.

2026-11-27T06:30:38Z  1294/6720 units saved; 5 active workers. 9.62 placements/s. 22.3 hours remaining. Worker errors: 0.

2026-11-27T06:40:30Z  1316/6720 units saved; 5 active workers. 7.56 placements/s. 28.2 hours remaining. Worker errors: 0.

2026-11-27T06:50:22Z  1337/6720 units saved; 5 active workers. 8.92 placements/s. 23.7 hours remaining. Worker errors: 0.

2026-11-27T07:00:14Z  1354/6720 units saved; 5 active workers. 7.74 placements/s. 27.2 hours remaining. Worker errors: 0.

2026-11-27T07:10:05Z  1378/6720 units saved; 5 active workers. 9.55 placements/s. 21.9 hours remaining. Worker errors: 0.

2026-11-27T07:19:58Z  1397/6720 units saved; 5 active workers. 6.65 placements/s. 31.2 hours remaining. Worker errors: 0.

2026-11-27T07:29:51Z  1409/6720 units saved; 5 active workers. 6.09 placements/s. 33.9 hours remaining. Worker errors: 0.

2026-11-27T07:39:45Z  1424/6720 units saved; 5 active workers. 4.08 placements/s. 50.5 hours remaining. Worker errors: 0.

2026-11-27T07:49:38Z  1432/6720 units saved; 5 active workers. 3.69 placements/s. 55.6 hours remaining. Worker errors: 0.

2026-11-27T07:59:31Z  1439/6720 units saved; 5 active workers. 3.73 placements/s. 54.8 hours remaining. Worker errors: 0.

2026-11-27T08:09:26Z  1448/6720 units saved; 5 active workers. 2.29 placements/s. 89.2 hours remaining. Worker errors: 0.

2026-11-27T08:19:16Z  1454/6720 units saved; 5 active workers. 2.45 placements/s. 83.1 hours remaining. Worker errors: 0.

2026-11-27T08:29:11Z  1455/6720 units saved; 5 active workers. 1.87 placements/s. 108.6 hours remaining. Worker errors: 0.

2026-11-27T08:39:06Z  1462/6720 units saved; 5 active workers. 2.49 placements/s. 81.6 hours remaining. Worker errors: 0.

2026-11-27T08:49:00Z  1469/6720 units saved; 5 active workers. 2.38 placements/s. 85.2 hours remaining. Worker errors: 0.

2026-11-27T08:58:53Z  1475/6720 units saved; 5 active workers. 4.04 placements/s. 50.0 hours remaining. Worker errors: 0.

2026-11-27T09:08:45Z  1492/6720 units saved; 5 active workers. 6.81 placements/s. 29.6 hours remaining. Worker errors: 0.

2026-11-27T09:18:39Z  1505/6720 units saved; 5 active workers. 5.44 placements/s. 36.8 hours remaining. Worker errors: 0.

2026-11-27T09:28:31Z  1529/6720 units saved; 5 active workers. 9.56 placements/s. 20.8 hours remaining. Worker errors: 0.

2026-11-27T09:38:23Z  1546/6720 units saved; 5 active workers. 7.09 placements/s. 27.9 hours remaining. Worker errors: 0.

2026-11-27T09:48:15Z  1568/6720 units saved; 5 active workers. 8.02 placements/s. 24.5 hours remaining. Worker errors: 0.

2026-11-27T09:58:07Z  1586/6720 units saved; 5 active workers. 7.48 placements/s. 26.1 hours remaining. Worker errors: 0.

2026-11-27T10:08:00Z  1601/6720 units saved; 5 active workers. 5.86 placements/s. 33.1 hours remaining. Worker errors: 0.

2026-11-27T10:17:52Z  1612/6720 units saved; 5 active workers. 4.86 placements/s. 39.8 hours remaining. Worker errors: 0.

2026-11-27T10:27:45Z  1624/6720 units saved; 5 active workers. 4.94 placements/s. 38.9 hours remaining. Worker errors: 0.

2026-11-27T10:37:39Z  1631/6720 units saved; 5 active workers. 3.22 placements/s. 59.6 hours remaining. Worker errors: 0.

2026-11-27T10:47:32Z  1642/6720 units saved; 5 active workers. 4.23 placements/s. 45.2 hours remaining. Worker errors: 0.

2026-11-27T10:57:25Z  1654/6720 units saved; 5 active workers. 4.70 placements/s. 40.5 hours remaining. Worker errors: 0.

2026-11-27T11:07:19Z  1661/6720 units saved; 5 active workers. 3.14 placements/s. 60.4 hours remaining. Worker errors: 0.

2026-11-27T11:17:12Z  1673/6720 units saved; 5 active workers. 4.34 placements/s. 43.5 hours remaining. Worker errors: 0.

2026-11-27T11:27:05Z  1685/6720 units saved; 5 active workers. 4.61 placements/s. 40.9 hours remaining. Worker errors: 0.

2026-11-27T11:36:58Z  1695/6720 units saved; 5 active workers. 4.81 placements/s. 39.0 hours remaining. Worker errors: 0.

2026-11-27T11:46:51Z  1708/6720 units saved; 5 active workers. 5.18 placements/s. 36.0 hours remaining. Worker errors: 0.

2026-11-27T11:56:43Z  1718/6720 units saved; 5 active workers. 3.81 placements/s. 48.8 hours remaining. Worker errors: 0.

2026-11-27T12:06:37Z  1727/6720 units saved; 5 active workers. 5.01 placements/s. 37.0 hours remaining. Worker errors: 0.

2026-11-27T12:16:30Z  1754/6720 units saved; 5 active workers. 9.99 placements/s. 18.4 hours remaining. Worker errors: 0.

2026-11-27T12:26:23Z  1773/6720 units saved; 5 active workers. 8.67 placements/s. 21.0 hours remaining. Worker errors: 0.

2026-11-27T12:36:16Z  1797/6720 units saved; 5 active workers. 10.30 placements/s. 17.6 hours remaining. Worker errors: 0.

2026-11-27T12:46:09Z  1826/6720 units saved; 5 active workers. 9.94 placements/s. 18.0 hours remaining. Worker errors: 0.

2026-11-27T12:56:02Z  1839/6720 units saved; 5 active workers. 5.54 placements/s. 32.1 hours remaining. Worker errors: 0.

2026-11-27T13:05:55Z  1851/6720 units saved; 5 active workers. 4.96 placements/s. 35.7 hours remaining. Worker errors: 0.

2026-11-27T13:15:48Z  1865/6720 units saved; 5 active workers. 6.22 placements/s. 28.3 hours remaining. Worker errors: 0.

2026-11-27T13:25:41Z  1886/6720 units saved; 5 active workers. 8.58 placements/s. 20.4 hours remaining. Worker errors: 0.

2026-11-27T13:35:33Z  1911/6720 units saved; 5 active workers. 10.82 placements/s. 16.0 hours remaining. Worker errors: 0.

2026-11-27T13:45:26Z  1925/6720 units saved; 5 active workers. 4.32 placements/s. 39.9 hours remaining. Worker errors: 0.

2026-11-27T13:55:19Z  1935/6720 units saved; 5 active workers. 4.83 placements/s. 35.5 hours remaining. Worker errors: 0.

2026-11-27T14:05:12Z  1949/6720 units saved; 5 active workers. 5.26 placements/s. 32.4 hours remaining. Worker errors: 0.

2026-11-27T14:15:05Z  1961/6720 units saved; 5 active workers. 4.15 placements/s. 41.0 hours remaining. Worker errors: 0.

2026-11-27T14:24:58Z  1974/6720 units saved; 5 active workers. 5.80 placements/s. 29.2 hours remaining. Worker errors: 0.

2026-11-27T14:34:51Z  1989/6720 units saved; 5 active workers. 6.12 placements/s. 27.5 hours remaining. Worker errors: 0.

2026-11-27T14:44:43Z  2004/6720 units saved; 5 active workers. 5.34 placements/s. 31.3 hours remaining. Worker errors: 0.

2026-11-27T14:54:38Z  2016/6720 units saved; 5 active workers. 5.43 placements/s. 30.6 hours remaining. Worker errors: 0.

2026-11-27T15:04:30Z  2030/6720 units saved; 5 active workers. 4.71 placements/s. 35.2 hours remaining. Worker errors: 0.

2026-11-27T15:14:23Z  2042/6720 units saved; 5 active workers. 4.94 placements/s. 33.3 hours remaining. Worker errors: 0.

2026-11-27T15:24:16Z  2054/6720 units saved; 5 active workers. 5.51 placements/s. 29.7 hours remaining. Worker errors: 0.

2026-11-27T15:34:08Z  2070/6720 units saved; 5 active workers. 7.46 placements/s. 21.8 hours remaining. Worker errors: 0.

2026-11-27T15:44:01Z  2093/6720 units saved; 5 active workers. 7.49 placements/s. 21.5 hours remaining. Worker errors: 0.

2026-11-27T15:53:54Z  2106/6720 units saved; 5 active workers. 5.40 placements/s. 29.7 hours remaining. Worker errors: 0.

2026-11-27T16:03:47Z  2120/6720 units saved; 5 active workers. 5.36 placements/s. 29.8 hours remaining. Worker errors: 0.

2026-11-27T16:13:39Z  2133/6720 units saved; 5 active workers. 5.95 placements/s. 26.6 hours remaining. Worker errors: 0.

2026-11-27T16:23:32Z  2148/6720 units saved; 5 active workers. 5.89 placements/s. 26.7 hours remaining. Worker errors: 0.

2026-11-27T16:33:24Z  2165/6720 units saved; 5 active workers. 6.48 placements/s. 24.1 hours remaining. Worker errors: 0.

2026-11-27T16:43:17Z  2181/6720 units saved; 5 active workers. 6.55 placements/s. 23.7 hours remaining. Worker errors: 0.

2026-11-27T16:53:10Z  2196/6720 units saved; 5 active workers. 6.31 placements/s. 24.4 hours remaining. Worker errors: 0.

2026-11-27T17:03:03Z  2208/6720 units saved; 5 active workers. 4.26 placements/s. 36.0 hours remaining. Worker errors: 0.

2026-11-27T17:12:56Z  2222/6720 units saved; 5 active workers. 5.26 placements/s. 29.0 hours remaining. Worker errors: 0.

2026-11-27T17:22:49Z  2234/6720 units saved; 5 active workers. 5.25 placements/s. 28.9 hours remaining. Worker errors: 0.

2026-11-27T17:32:41Z  2246/6720 units saved; 5 active workers. 5.24 placements/s. 28.8 hours remaining. Worker errors: 0.

2026-11-27T17:42:34Z  2262/6720 units saved; 5 active workers. 6.49 placements/s. 23.1 hours remaining. Worker errors: 0.

2026-11-27T17:52:27Z  2282/6720 units saved; 5 active workers. 7.87 placements/s. 18.9 hours remaining. Worker errors: 0.

2026-11-27T18:02:20Z  2295/6720 units saved; 5 active workers. 5.60 placements/s. 26.4 hours remaining. Worker errors: 0.

2026-11-27T18:12:12Z  2310/6720 units saved; 5 active workers. 5.96 placements/s. 24.6 hours remaining. Worker errors: 0.

2026-11-27T18:22:05Z  2325/6720 units saved; 5 active workers. 5.83 placements/s. 25.0 hours remaining. Worker errors: 0.

2026-11-27T18:31:58Z  2339/6720 units saved; 5 active workers. 5.34 placements/s. 27.1 hours remaining. Worker errors: 0.

2026-11-27T18:41:51Z  2355/6720 units saved; 5 active workers. 5.53 placements/s. 26.0 hours remaining. Worker errors: 0.

2026-11-27T18:51:42Z  2379/6720 units saved; 5 active workers. 9.83 placements/s. 14.5 hours remaining. Worker errors: 0.

2026-11-27T19:01:34Z  2405/6720 units saved; 5 active workers. 9.86 placements/s. 14.3 hours remaining. Worker errors: 0.

2026-11-27T19:11:26Z  2432/6720 units saved; 5 active workers. 9.73 placements/s. 14.3 hours remaining. Worker errors: 0.

2026-11-27T19:21:17Z  2454/6720 units saved; 5 active workers. 9.20 placements/s. 14.9 hours remaining. Worker errors: 0.

2026-11-27T19:31:09Z  2478/6720 units saved; 5 active workers. 10.07 placements/s. 13.5 hours remaining. Worker errors: 0.

2026-11-27T19:41:01Z  2502/6720 units saved; 5 active workers. 8.83 placements/s. 15.2 hours remaining. Worker errors: 0.

2026-11-27T19:50:53Z  2523/6720 units saved; 5 active workers. 8.81 placements/s. 15.0 hours remaining. Worker errors: 0.

2026-11-27T20:00:45Z  2544/6720 units saved; 5 active workers. 9.07 placements/s. 14.5 hours remaining. Worker errors: 0.

2026-11-27T20:10:36Z  2574/6720 units saved; 5 active workers. 11.19 placements/s. 11.5 hours remaining. Worker errors: 0.

2026-11-27T20:20:28Z  2598/6720 units saved; 5 active workers. 9.69 placements/s. 13.2 hours remaining. Worker errors: 0.

2026-11-27T20:30:20Z  2622/6720 units saved; 5 active workers. 9.28 placements/s. 13.6 hours remaining. Worker errors: 0.

2026-11-27T20:40:12Z  2645/6720 units saved; 5 active workers. 9.98 placements/s. 12.5 hours remaining. Worker errors: 0.

2026-11-27T20:50:03Z  2672/6720 units saved; 5 active workers. 9.91 placements/s. 12.4 hours remaining. Worker errors: 0.

2026-11-27T20:59:55Z  2693/6720 units saved; 5 active workers. 8.80 placements/s. 13.8 hours remaining. Worker errors: 0.

2026-11-27T21:09:47Z  2718/6720 units saved; 5 active workers. 10.13 placements/s. 11.8 hours remaining. Worker errors: 0.

2026-11-27T21:19:39Z  2745/6720 units saved; 5 active workers. 9.97 placements/s. 11.8 hours remaining. Worker errors: 0.

2026-11-27T21:29:31Z  2768/6720 units saved; 5 active workers. 8.47 placements/s. 13.7 hours remaining. Worker errors: 0.

2026-11-27T21:39:22Z  2789/6720 units saved; 5 active workers. 9.19 placements/s. 12.5 hours remaining. Worker errors: 0.

2026-11-27T21:49:14Z  2811/6720 units saved; 5 active workers. 8.93 placements/s. 12.7 hours remaining. Worker errors: 0.

2026-11-27T21:59:06Z  2828/6720 units saved; 5 active workers. 7.25 placements/s. 15.5 hours remaining. Worker errors: 0.

2026-11-27T22:08:58Z  2853/6720 units saved; 5 active workers. 10.65 placements/s. 10.4 hours remaining. Worker errors: 0.

2026-11-27T22:18:49Z  2871/6720 units saved; 5 active workers. 7.26 placements/s. 15.1 hours remaining. Worker errors: 0.

2026-11-27T22:28:41Z  2913/6720 units saved; 5 active workers. 8.77 placements/s. 12.3 hours remaining. Worker errors: 0.

2026-11-27T22:38:33Z  2972/6720 units saved; 5 active workers. 8.92 placements/s. 11.9 hours remaining. Worker errors: 0.

2026-11-27T22:48:25Z  3029/6720 units saved; 5 active workers. 8.85 placements/s. 11.9 hours remaining. Worker errors: 0.

2026-11-27T22:58:17Z  3080/6720 units saved; 5 active workers. 8.52 placements/s. 12.2 hours remaining. Worker errors: 0.

2026-11-27T23:08:09Z  3128/6720 units saved; 5 active workers. 8.07 placements/s. 12.7 hours remaining. Worker errors: 0.

2026-11-27T23:18:00Z  3177/6720 units saved; 5 active workers. 10.18 placements/s. 9.9 hours remaining. Worker errors: 0.

2026-11-27T23:27:52Z  3269/6720 units saved; 5 active workers. 12.01 placements/s. 8.2 hours remaining. Worker errors: 0.

2026-11-27T23:37:44Z  3320/6720 units saved; 5 active workers. 8.51 placements/s. 11.4 hours remaining. Worker errors: 0.

2026-11-27T23:47:36Z  3368/6720 units saved; 5 active workers. 8.86 placements/s. 10.8 hours remaining. Worker errors: 0.

2026-11-27T23:57:28Z  3428/6720 units saved; 5 active workers. 8.88 placements/s. 10.6 hours remaining. Worker errors: 0.

2026-11-28T00:07:20Z  3479/6720 units saved; 5 active workers. 8.49 placements/s. 10.9 hours remaining. Worker errors: 0.

2026-11-28T00:17:12Z  3527/6720 units saved; 5 active workers. 8.67 placements/s. 10.5 hours remaining. Worker errors: 0.

2026-11-28T00:27:03Z  3608/6720 units saved; 5 active workers. 14.46 placements/s. 6.2 hours remaining. Worker errors: 0.

2026-11-28T00:36:55Z  3671/6720 units saved; 5 active workers. 10.03 placements/s. 8.8 hours remaining. Worker errors: 0.

2026-11-28T00:46:47Z  3722/6720 units saved; 5 active workers. 8.79 placements/s. 9.8 hours remaining. Worker errors: 0.

2026-11-28T00:56:39Z  3777/6720 units saved; 5 active workers. 8.10 placements/s. 10.5 hours remaining. Worker errors: 0.

2026-11-28T01:06:31Z  3825/6720 units saved; 5 active workers. 8.41 placements/s. 9.9 hours remaining. Worker errors: 0.

2026-11-28T01:16:22Z  3902/6720 units saved; 5 active workers. 14.35 placements/s. 5.7 hours remaining. Worker errors: 0.

2026-11-28T01:26:14Z  3968/6720 units saved; 5 active workers. 8.91 placements/s. 9.0 hours remaining. Worker errors: 0.

2026-11-28T01:36:06Z  4022/6720 units saved; 5 active workers. 9.22 placements/s. 8.5 hours remaining. Worker errors: 0.

2026-11-28T01:45:58Z  4070/6720 units saved; 5 active workers. 7.68 placements/s. 10.0 hours remaining. Worker errors: 0.

2026-11-28T01:55:50Z  4124/6720 units saved; 5 active workers. 8.13 placements/s. 9.3 hours remaining. Worker errors: 0.

2026-11-28T02:05:42Z  4184/6720 units saved; 5 active workers. 10.86 placements/s. 6.8 hours remaining. Worker errors: 0.

2026-11-28T02:15:34Z  4247/6720 units saved; 5 active workers. 9.58 placements/s. 7.6 hours remaining. Worker errors: 0.

2026-11-28T02:25:26Z  4295/6720 units saved; 5 active workers. 7.83 placements/s. 9.1 hours remaining. Worker errors: 0.

2026-11-28T02:35:18Z  4349/6720 units saved; 5 active workers. 9.33 placements/s. 7.5 hours remaining. Worker errors: 0.

2026-11-28T02:45:10Z  4412/6720 units saved; 5 active workers. 9.82 placements/s. 6.9 hours remaining. Worker errors: 0.

2026-11-28T02:55:02Z  4454/6720 units saved; 5 active workers. 6.97 placements/s. 9.6 hours remaining. Worker errors: 0.

2026-11-28T03:04:54Z  4520/6720 units saved; 5 active workers. 11.97 placements/s. 5.4 hours remaining. Worker errors: 0.

2026-11-28T03:14:46Z  4583/6720 units saved; 5 active workers. 8.94 placements/s. 7.1 hours remaining. Worker errors: 0.

2026-11-28T03:24:38Z  4641/6720 units saved; 5 active workers. 10.39 placements/s. 6.0 hours remaining. Worker errors: 0.

2026-11-28T03:34:30Z  4701/6720 units saved; 5 active workers. 9.46 placements/s. 6.4 hours remaining. Worker errors: 0.

2026-11-28T03:44:22Z  4760/6720 units saved; 5 active workers. 8.39 placements/s. 7.0 hours remaining. Worker errors: 0.

2026-11-28T03:54:15Z  4798/6720 units saved; 5 active workers. 7.08 placements/s. 8.1 hours remaining. Worker errors: 0.

2026-11-28T04:04:07Z  4820/6720 units saved; 5 active workers. 6.64 placements/s. 8.5 hours remaining. Worker errors: 0.

2026-11-28T04:13:59Z  4842/6720 units saved; 5 active workers. 7.24 placements/s. 7.6 hours remaining. Worker errors: 0.

2026-11-28T04:23:51Z  4866/6720 units saved; 5 active workers. 8.55 placements/s. 6.3 hours remaining. Worker errors: 0.

2026-11-28T04:33:43Z  4894/6720 units saved; 5 active workers. 9.53 placements/s. 5.5 hours remaining. Worker errors: 0.

2026-11-28T04:43:35Z  4922/6720 units saved; 5 active workers. 9.89 placements/s. 5.1 hours remaining. Worker errors: 0.

2026-11-28T04:53:27Z  4952/6720 units saved; 5 active workers. 9.67 placements/s. 5.1 hours remaining. Worker errors: 0.

2026-11-28T05:03:19Z  4984/6720 units saved; 5 active workers. 9.56 placements/s. 5.0 hours remaining. Worker errors: 0.

2026-11-28T05:13:11Z  5012/6720 units saved; 5 active workers. 8.78 placements/s. 5.3 hours remaining. Worker errors: 0.

2026-11-28T05:23:03Z  5036/6720 units saved; 5 active workers. 8.67 placements/s. 5.2 hours remaining. Worker errors: 0.

2026-11-28T05:32:55Z  5070/6720 units saved; 5 active workers. 10.21 placements/s. 4.2 hours remaining. Worker errors: 0.

2026-11-28T05:42:47Z  5100/6720 units saved; 5 active workers. 8.55 placements/s. 4.9 hours remaining. Worker errors: 0.

2026-11-28T05:52:39Z  5132/6720 units saved; 5 active workers. 8.71 placements/s. 4.6 hours remaining. Worker errors: 0.

2026-11-28T06:02:32Z  5160/6720 units saved; 5 active workers. 8.23 placements/s. 4.7 hours remaining. Worker errors: 0.

2026-11-28T06:12:24Z  5194/6720 units saved; 5 active workers. 8.50 placements/s. 4.4 hours remaining. Worker errors: 0.

2026-11-28T06:22:16Z  5224/6720 units saved; 5 active workers. 8.06 placements/s. 4.5 hours remaining. Worker errors: 0.

2026-11-28T06:32:11Z  5248/6720 units saved; 5 active workers. 5.57 placements/s. 6.3 hours remaining. Worker errors: 0.

2026-11-28T06:42:04Z  5268/6720 units saved; 5 active workers. 5.51 placements/s. 6.2 hours remaining. Worker errors: 0.

2026-11-28T06:51:58Z  5286/6720 units saved; 5 active workers. 4.04 placements/s. 8.3 hours remaining. Worker errors: 0.

2026-11-28T07:01:49Z  5304/6720 units saved; 5 active workers. 2.74 placements/s. 12.1 hours remaining. Worker errors: 0.

2026-11-28T07:11:43Z  5324/6720 units saved; 5 active workers. 4.93 placements/s. 6.5 hours remaining. Worker errors: 0.

2026-11-28T07:21:37Z  5346/6720 units saved; 5 active workers. 5.75 placements/s. 5.5 hours remaining. Worker errors: 0.

2026-11-28T07:31:32Z  5366/6720 units saved; 5 active workers. 4.27 placements/s. 7.1 hours remaining. Worker errors: 0.

2026-11-28T07:41:23Z  5388/6720 units saved; 5 active workers. 3.59 placements/s. 8.3 hours remaining. Worker errors: 0.

2026-11-28T07:51:18Z  5396/6720 units saved; 5 active workers. 3.62 placements/s. 8.0 hours remaining. Worker errors: 0.

2026-11-28T08:01:13Z  5410/6720 units saved; 5 active workers. 2.33 placements/s. 12.3 hours remaining. Worker errors: 0.

2026-11-28T08:11:06Z  5412/6720 units saved; 5 active workers. 2.86 placements/s. 9.9 hours remaining. Worker errors: 0.

2026-11-28T08:20:57Z  5424/6720 units saved; 5 active workers. 2.77 placements/s. 10.1 hours remaining. Worker errors: 0.

2026-11-28T08:30:48Z  5436/6720 units saved; 5 active workers. 4.19 placements/s. 6.5 hours remaining. Worker errors: 0.

2026-11-28T08:40:43Z  5458/6720 units saved; 5 active workers. 4.93 placements/s. 5.4 hours remaining. Worker errors: 0.

2026-11-28T08:50:38Z  5470/6720 units saved; 5 active workers. 3.83 placements/s. 6.8 hours remaining. Worker errors: 0.

2026-11-28T09:00:30Z  5498/6720 units saved; 5 active workers. 8.47 placements/s. 2.9 hours remaining. Worker errors: 0.

2026-11-28T09:10:23Z  5520/6720 units saved; 5 active workers. 6.05 placements/s. 3.9 hours remaining. Worker errors: 0.

2026-11-28T09:20:16Z  5546/6720 units saved; 5 active workers. 6.54 placements/s. 3.4 hours remaining. Worker errors: 0.

2026-11-28T09:30:08Z  5574/6720 units saved; 5 active workers. 7.01 placements/s. 3.0 hours remaining. Worker errors: 0.

2026-11-28T09:40:01Z  5600/6720 units saved; 5 active workers. 6.74 placements/s. 3.0 hours remaining. Worker errors: 0.

2026-11-28T09:49:54Z  5628/6720 units saved; 5 active workers. 7.76 placements/s. 2.4 hours remaining. Worker errors: 0.

2026-11-28T09:59:47Z  5662/6720 units saved; 5 active workers. 8.58 placements/s. 2.1 hours remaining. Worker errors: 0.

2026-11-28T10:09:41Z  5692/6720 units saved; 5 active workers. 6.97 placements/s. 2.4 hours remaining. Worker errors: 0.

2026-11-28T10:19:35Z  5716/6720 units saved; 5 active workers. 5.31 placements/s. 2.9 hours remaining. Worker errors: 0.

2026-11-28T10:29:28Z  5748/6720 units saved; 5 active workers. 6.87 placements/s. 2.1 hours remaining. Worker errors: 0.

2026-11-28T10:39:21Z  5784/6720 units saved; 5 active workers. 8.69 placements/s. 1.5 hours remaining. Worker errors: 0.

2026-11-28T10:49:13Z  5840/6720 units saved; 5 active workers. 10.21 placements/s. 1.1 hours remaining. Worker errors: 0.

2026-11-28T10:59:05Z  5890/6720 units saved; 5 active workers. 8.78 placements/s. 1.1 hours remaining. Worker errors: 0.

2026-11-28T11:08:57Z  5932/6720 units saved; 5 active workers. 8.73 placements/s. 1.0 hours remaining. Worker errors: 0.

2026-11-28T11:18:49Z  5996/6720 units saved; 5 active workers. 9.00 placements/s. 0.8 hours remaining. Worker errors: 0.

2026-11-28T11:28:41Z  6094/6720 units saved; 5 active workers. 9.63 placements/s. 0.6 hours remaining. Worker errors: 0.

2026-11-28T11:38:33Z  6194/6720 units saved; 5 active workers. 8.83 placements/s. 0.4 hours remaining. Worker errors: 0.

2026-11-28T11:48:25Z  6312/6720 units saved; 5 active workers. 8.94 placements/s. 0.3 hours remaining. Worker errors: 0.

2026-11-28T11:58:18Z  6444/6720 units saved; 5 active workers. 9.05 placements/s. 0.1 hours remaining. Worker errors: 0.

2026-11-28T12:07:57Z  All 6720 units saved. Collecting all raw per-shape arrays and reading out prime 67108819.

2026-11-28T12:07:57Z  In /home/us13/i8theta-s3p3/package-v1.1, ran python3 i8theta.py collect s3 /home/us13/i8theta-s3p3/OUT-67108819-o2. Output: COLLECT-67108819.txt.

2026-11-28T12:08:08Z  s3: 6720 of 6720 units present; 967680 canonical placements; 177.7 CPU-hours Five complete raw arrays verified.

2026-11-28T12:08:08Z  In /home/us13/i8theta-s3p3/package-v1.1, ran python3 readout.py /home/us13/i8theta-s3p3/OUT-67108819-o2/s3_result.json --json /home/us13/i8theta-s3p3/READOUT-67108819.json. Output: READOUT-67108819.txt.

2026-11-28T12:08:09Z  In /home/us13/i8theta-s3p3, ran tar -czf /home/us13/i8theta-s3p3/S3-67108819-o2.tar.gz.partial OUT-67108819-o2 operator-s3p3.py GATE-P2.txt STAGING-INTEGRITY.txt SELFTEST-67108819.txt RUN-OUTPUT.log COLLECT-67108819.txt READOUT-67108819.txt READOUT-67108819.json. Output: ARCHIVE-67108819.txt.

2026-11-28T12:08:13Z  67108819: 6720/6720 units, 0 worker errors. Raw s3_result.json SHA256 87db15558f88429a9461f96f98b6972a89a92af0da9ca618d9730a442427e610. Collection archive S3-67108819-o2.tar.gz, SHA256 c9f04d055a0989b32313fcb5cf1ad90d6e6110140d3f457b48bc6df3e0ad352e.
