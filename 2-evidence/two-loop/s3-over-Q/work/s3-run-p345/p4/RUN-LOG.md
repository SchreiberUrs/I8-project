# Fourth-prime run 67108777

2026-11-27T07:19:21Z  Current CONTROLLER-GO-P4.md SHA256 5a2cef2bd99d4235f0c2bc2de2d7299186cdb8392941a7bf4c18e93534369ab5. Owner approved orientation 2, five workers, after the third-prime gate. The registered third-prime row must be the sole pass with c = 26869742. Shared STOP path is work/s3-run-p345/STOP.

Gate pending. Third-prime status running, 1378/6720 units, 0 errors. Fourth-prime workers: 0.

2026-11-27T07:20:59Z  Published gated launcher operator-s3p4.py, SHA256 a0e2a392952c4f533c0e56f6bc5fd826f74374ee4e36a29fdd130b33fc5f39e0. Based on verified operator-s3p3.py SHA256 3a6268a03f45a7b10381dcbcc6f8580a23dc4f565ded3aace32f830ca7c538e5. The new output and state are isolated in p4. It polls the predecessor every ten minutes and polls shared STOP every five seconds or faster. Production prime is fixed to 67108777.

2026-11-27T07:21:57Z  Installed the Ubuntu launcher and ran isolated setup fixtures. The live gate is pending.

    operator-s3p4.py: OK
    Verdict fixtures: registered unique pass accepted; ten wrong or ambiguous cases rejected.
    Isolated publication and shared STOP checks passed, including rejection of incomplete coverage, worker error, result digest mismatch, and edited readout.
    STOP process-group cleanup and separate output paths verified; fourth-prime production was not invoked.
    Current third-prime PIDs: [6615, 7797, 7799, 7800, 7801, 7802, 7803]
    P3 PID 7797: nice=0, SCHED_OTHER, BLAS/OMP threads=1.
    P3 PID 7799: nice=0, SCHED_OTHER, BLAS/OMP threads=1.
    P3 PID 7800: nice=0, SCHED_OTHER, BLAS/OMP threads=1.
    P3 PID 7801: nice=0, SCHED_OTHER, BLAS/OMP threads=1.
    P3 PID 7802: nice=0, SCHED_OTHER, BLAS/OMP threads=1.
    P3 PID 7803: nice=0, SCHED_OTHER, BLAS/OMP threads=1.
    a0e2a392952c4f533c0e56f6bc5fd826f74374ee4e36a29fdd130b33fc5f39e0  operator-s3p4.py

2026-11-27T07:22:22Z  Starting the detached waiting gate. Ubuntu command to launch or resume after the shared STOP is removed or after a reboot:

```bash
set -euo pipefail
base=/home/us13/i8theta-s3p4
cd -- "$base"
printf '%s  operator-s3p4.py\n' 'a0e2a392952c4f533c0e56f6bc5fd826f74374ee4e36a29fdd130b33fc5f39e0' | sha256sum --check --strict --status -
tmux -S "$base/tmp/tmux.sock" new-session -d -s i8-s3p4 -c "$base" 'exec python3 -Bu operator-s3p4.py'
tmux -S "$base/tmp/tmux.sock" display-message -p -t i8-s3p4 '#{pane_pid}'
```
Complete units in /home/us13/i8theta-s3p4/OUT-67108777-o2 are retained. The exclusive local lock prevents duplicate launches.

Ubuntu gate pane PID 9171. Windows WSL client PID 13268.

```powershell
wsl.exe --distribution Ubuntu --user us13 --cd /home/us13/i8theta-s3p4 --exec /usr/bin/tail --pid=9171 -s 10 -f /dev/null
```

2026-11-27T07:22:23Z  Gate pending. Third-prime status running, 1397/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T07:32:23Z  Gate pending. Third-prime status running, 1409/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T07:42:24Z  Gate pending. Third-prime status running, 1424/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T07:52:24Z  Gate pending. Third-prime status running, 1432/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T08:02:25Z  Gate pending. Third-prime status running, 1439/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T08:12:25Z  Gate pending. Third-prime status running, 1448/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T08:22:26Z  Gate pending. Third-prime status running, 1454/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T08:32:27Z  Gate pending. Third-prime status running, 1455/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T08:42:27Z  Gate pending. Third-prime status running, 1462/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T08:52:28Z  Gate pending. Third-prime status running, 1469/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T09:02:28Z  Gate pending. Third-prime status running, 1475/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T09:12:28Z  Gate pending. Third-prime status running, 1492/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T09:22:28Z  Gate pending. Third-prime status running, 1505/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T09:32:28Z  Gate pending. Third-prime status running, 1529/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T09:42:28Z  Gate pending. Third-prime status running, 1546/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T09:52:29Z  Gate pending. Third-prime status running, 1568/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T10:02:29Z  Gate pending. Third-prime status running, 1586/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T10:12:29Z  Gate pending. Third-prime status running, 1601/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T10:22:29Z  Gate pending. Third-prime status running, 1612/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T10:32:29Z  Gate pending. Third-prime status running, 1624/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T10:42:29Z  Gate pending. Third-prime status running, 1631/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T10:52:29Z  Gate pending. Third-prime status running, 1642/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T11:02:30Z  Gate pending. Third-prime status running, 1654/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T11:12:30Z  Gate pending. Third-prime status running, 1661/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T11:22:30Z  Gate pending. Third-prime status running, 1673/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T11:32:30Z  Gate pending. Third-prime status running, 1685/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T11:42:30Z  Gate pending. Third-prime status running, 1695/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T11:52:31Z  Gate pending. Third-prime status running, 1708/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T12:02:31Z  Gate pending. Third-prime status running, 1718/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T12:12:31Z  Gate pending. Third-prime status running, 1727/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T12:22:31Z  Gate pending. Third-prime status running, 1754/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T12:32:31Z  Gate pending. Third-prime status running, 1773/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T12:42:31Z  Gate pending. Third-prime status running, 1797/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T12:52:32Z  Gate pending. Third-prime status running, 1826/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T13:02:32Z  Gate pending. Third-prime status running, 1839/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T13:12:32Z  Gate pending. Third-prime status running, 1851/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T13:22:32Z  Gate pending. Third-prime status running, 1865/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T13:32:32Z  Gate pending. Third-prime status running, 1886/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T13:42:32Z  Gate pending. Third-prime status running, 1911/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T13:52:33Z  Gate pending. Third-prime status running, 1925/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T14:02:33Z  Gate pending. Third-prime status running, 1935/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T14:12:33Z  Gate pending. Third-prime status running, 1949/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T14:22:33Z  Gate pending. Third-prime status running, 1961/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T14:32:33Z  Gate pending. Third-prime status running, 1974/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T14:42:33Z  Gate pending. Third-prime status running, 1989/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T14:52:33Z  Gate pending. Third-prime status running, 2004/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T15:02:34Z  Gate pending. Third-prime status running, 2016/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T15:12:34Z  Gate pending. Third-prime status running, 2030/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T15:22:34Z  Gate pending. Third-prime status running, 2042/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T15:32:34Z  Gate pending. Third-prime status running, 2054/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T15:42:34Z  Gate pending. Third-prime status running, 2070/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T15:52:34Z  Gate pending. Third-prime status running, 2093/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T16:02:34Z  Gate pending. Third-prime status running, 2106/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T16:12:35Z  Gate pending. Third-prime status running, 2120/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T16:22:35Z  Gate pending. Third-prime status running, 2133/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T16:32:35Z  Gate pending. Third-prime status running, 2148/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T16:42:35Z  Gate pending. Third-prime status running, 2165/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T16:52:35Z  Gate pending. Third-prime status running, 2181/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T17:02:35Z  Gate pending. Third-prime status running, 2196/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T17:12:35Z  Gate pending. Third-prime status running, 2208/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T17:22:36Z  Gate pending. Third-prime status running, 2222/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T17:32:36Z  Gate pending. Third-prime status running, 2234/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T17:42:36Z  Gate pending. Third-prime status running, 2262/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T17:52:36Z  Gate pending. Third-prime status running, 2282/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T18:02:36Z  Gate pending. Third-prime status running, 2295/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T18:12:36Z  Gate pending. Third-prime status running, 2310/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T18:22:37Z  Gate pending. Third-prime status running, 2325/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T18:32:37Z  Gate pending. Third-prime status running, 2339/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T18:42:37Z  Gate pending. Third-prime status running, 2355/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T18:52:37Z  Gate pending. Third-prime status running, 2379/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T19:02:37Z  Gate pending. Third-prime status running, 2405/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T19:12:37Z  Gate pending. Third-prime status running, 2432/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T19:22:37Z  Gate pending. Third-prime status running, 2454/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T19:32:37Z  Gate pending. Third-prime status running, 2478/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T19:42:37Z  Gate pending. Third-prime status running, 2502/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T19:52:37Z  Gate pending. Third-prime status running, 2523/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T20:02:37Z  Gate pending. Third-prime status running, 2544/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T20:12:38Z  Gate pending. Third-prime status running, 2574/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T20:22:38Z  Gate pending. Third-prime status running, 2598/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T20:32:38Z  Gate pending. Third-prime status running, 2622/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T20:42:38Z  Gate pending. Third-prime status running, 2645/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T20:52:38Z  Gate pending. Third-prime status running, 2672/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T21:02:38Z  Gate pending. Third-prime status running, 2693/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T21:12:38Z  Gate pending. Third-prime status running, 2718/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T21:22:38Z  Gate pending. Third-prime status running, 2745/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T21:32:38Z  Gate pending. Third-prime status running, 2768/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T21:42:38Z  Gate pending. Third-prime status running, 2789/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T21:52:38Z  Gate pending. Third-prime status running, 2811/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T22:02:39Z  Gate pending. Third-prime status running, 2828/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T22:12:39Z  Gate pending. Third-prime status running, 2853/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T22:22:39Z  Gate pending. Third-prime status running, 2871/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T22:32:39Z  Gate pending. Third-prime status running, 2913/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T22:42:39Z  Gate pending. Third-prime status running, 2972/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T22:52:39Z  Gate pending. Third-prime status running, 3029/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T23:02:39Z  Gate pending. Third-prime status running, 3080/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T23:12:39Z  Gate pending. Third-prime status running, 3128/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T23:22:39Z  Gate pending. Third-prime status running, 3177/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T23:32:39Z  Gate pending. Third-prime status running, 3269/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T23:42:39Z  Gate pending. Third-prime status running, 3320/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-27T23:52:39Z  Gate pending. Third-prime status running, 3368/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T00:02:40Z  Gate pending. Third-prime status running, 3428/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T00:12:40Z  Gate pending. Third-prime status running, 3479/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T00:22:40Z  Gate pending. Third-prime status running, 3527/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T00:32:40Z  Gate pending. Third-prime status running, 3608/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T00:42:40Z  Gate pending. Third-prime status running, 3671/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T00:52:40Z  Gate pending. Third-prime status running, 3722/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T01:02:40Z  Gate pending. Third-prime status running, 3777/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T01:12:40Z  Gate pending. Third-prime status running, 3825/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T01:22:40Z  Gate pending. Third-prime status running, 3902/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T01:32:40Z  Gate pending. Third-prime status running, 3968/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T01:42:40Z  Gate pending. Third-prime status running, 4022/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T01:52:41Z  Gate pending. Third-prime status running, 4070/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T02:02:41Z  Gate pending. Third-prime status running, 4124/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T02:12:41Z  Gate pending. Third-prime status running, 4184/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T02:22:41Z  Gate pending. Third-prime status running, 4247/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T02:32:41Z  Gate pending. Third-prime status running, 4295/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T02:42:41Z  Gate pending. Third-prime status running, 4349/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T02:52:41Z  Gate pending. Third-prime status running, 4412/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T03:02:41Z  Gate pending. Third-prime status running, 4454/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T03:12:41Z  Gate pending. Third-prime status running, 4520/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T03:22:41Z  Gate pending. Third-prime status running, 4583/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T03:32:41Z  Gate pending. Third-prime status running, 4641/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T03:42:41Z  Gate pending. Third-prime status running, 4701/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T03:52:42Z  Gate pending. Third-prime status running, 4760/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T04:02:42Z  Gate pending. Third-prime status running, 4798/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T04:12:42Z  Gate pending. Third-prime status running, 4820/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T04:22:42Z  Gate pending. Third-prime status running, 4842/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T04:32:42Z  Gate pending. Third-prime status running, 4866/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T04:42:42Z  Gate pending. Third-prime status running, 4894/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T04:52:42Z  Gate pending. Third-prime status running, 4922/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T05:02:42Z  Gate pending. Third-prime status running, 4952/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T05:12:42Z  Gate pending. Third-prime status running, 4984/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T05:22:42Z  Gate pending. Third-prime status running, 5012/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T05:32:43Z  Gate pending. Third-prime status running, 5036/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T05:42:43Z  Gate pending. Third-prime status running, 5070/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T05:52:43Z  Gate pending. Third-prime status running, 5132/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T06:02:43Z  Gate pending. Third-prime status running, 5160/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T06:12:43Z  Gate pending. Third-prime status running, 5194/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T06:22:43Z  Gate pending. Third-prime status running, 5224/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T06:32:43Z  Gate pending. Third-prime status running, 5248/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T06:42:43Z  Gate pending. Third-prime status running, 5268/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T06:52:44Z  Gate pending. Third-prime status running, 5286/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T07:02:44Z  Gate pending. Third-prime status running, 5304/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T07:12:44Z  Gate pending. Third-prime status running, 5324/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T07:22:44Z  Gate pending. Third-prime status running, 5346/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T07:32:45Z  Gate pending. Third-prime status running, 5366/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T07:42:45Z  Gate pending. Third-prime status running, 5388/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T07:52:45Z  Gate pending. Third-prime status running, 5396/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T08:02:45Z  Gate pending. Third-prime status running, 5410/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T08:12:46Z  Gate pending. Third-prime status running, 5412/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T08:22:46Z  Gate pending. Third-prime status running, 5424/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T08:32:47Z  Gate pending. Third-prime status running, 5436/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T08:42:47Z  Gate pending. Third-prime status running, 5458/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T08:52:47Z  Gate pending. Third-prime status running, 5470/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T09:02:47Z  Gate pending. Third-prime status running, 5498/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T09:12:47Z  Gate pending. Third-prime status running, 5520/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T09:22:47Z  Gate pending. Third-prime status running, 5546/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T09:32:48Z  Gate pending. Third-prime status running, 5574/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T09:42:48Z  Gate pending. Third-prime status running, 5600/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T09:52:48Z  Gate pending. Third-prime status running, 5628/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T10:02:48Z  Gate pending. Third-prime status running, 5662/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T10:12:48Z  Gate pending. Third-prime status running, 5692/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T10:22:49Z  Gate pending. Third-prime status running, 5716/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T10:32:49Z  Gate pending. Third-prime status running, 5748/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T10:42:49Z  Gate pending. Third-prime status running, 5784/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T10:52:49Z  Gate pending. Third-prime status running, 5840/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T11:02:49Z  Gate pending. Third-prime status running, 5890/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T11:12:49Z  Gate pending. Third-prime status running, 5932/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T11:22:49Z  Gate pending. Third-prime status running, 5996/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T11:32:49Z  Gate pending. Third-prime status running, 6094/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T11:42:49Z  Gate pending. Third-prime status running, 6194/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T11:52:50Z  Gate pending. Third-prime status running, 6312/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T12:02:50Z  Gate pending. Third-prime status running, 6444/6720 units, 0 errors; matching PIDs [6615, 7797, 7799, 7800, 7801, 7802, 7803]. Fourth-prime workers: 0.

2026-11-28T12:12:50Z  Gate passed. Published third-prime evidence follows.

    P3 state=done, units_completed=6720, total_units=6720, errors=0.
    s3: 6720 of 6720 units present; 967680 canonical placements; 177.7 CPU-hours
    Verified SHA256SUMS-67108819 SHA256 a4ed5f00bf96b6785e331c60bfaa4c6a08065c2623d5ca65b59d3b9c3e888498
    87db15558f88429a9461f96f98b6972a89a92af0da9ca618d9730a442427e610  s3_result_67108819.json
    e1b3e9c3e785d86e288aeca6f1388e3a630de29a6ebf0c0f22a05b382347e23e  COLLECT-67108819.txt
    d97dc2773cf82e3db571dad7ce633c511af8c84901c8e9948841aa0b34875760  READOUT-67108819.txt
    833c7fbf078cf3011d120453e18426a13d479c9519061242e7887e494082b9db  READOUT-67108819.json
    c9f04d055a0989b32313fcb5cf1ad90d6e6110140d3f457b48bc6df3e0ad352e  S3-67108819-o2.tar.gz
    e676984d469333241c819b8728a0710159605d42566d2a702c0ceaef2eaf37ef  RUN-INFO-67108819.json
    shapes present: 166, 256, 346, 355, 445; orientations [2]; hypotheses tested: 16; prime 67108819
    ONE ORIENTATION ONLY: read as A = +X[2]/4. Right only if the sum of the two orientations lies in D(J) (see the readout of a run with both).
    eps -1  signs +166 +256 +346 +355 +445 : PASS, conditions satisfied 32 of 32; c = 26869742, b^3 = -c = 40239077 (mod p)
    Readout JSON: {"c": 26869742, "complete": true, "eps": -1, "orientation_relation": null, "orientations": [2], "package_version": "1.1", "passing_hypotheses": 1, "prime": 67108819, "signs": {"166": 1, "256": 1, "346": 1, "355": 1, "445": 1}, "what": "I8 readout"}
    Shared work/s3-run-p345/STOP absent. Third-prime operator, launcher and workers exited; matching PIDs: [].

2026-11-28T12:12:50Z  Verifying the sealed staging inventory before copying the package.

2026-11-28T12:12:50Z  In /mnt/c/Users/us13/Dropbox/nLab materials/I8-workspace/work/s3-run-p345/staging, ran nice -n 19 taskset -c 0 sha256sum -c '/mnt/c/Users/us13/Dropbox/nLab materials/I8-workspace/work/char0/outbox/PREP-staging-2.sha256'. Output: STAGING-INTEGRITY.txt.

2026-11-28T12:13:02Z  35 sealed package files verified on the Ubuntu copy. detector_67108777.npz 045c17f67679ae88b9b6533cd7e6bc3665f0cf7187cc9b894335c77427c0e120; golden_67108777.json 89df479c1e03d0a0c2f8983a5293ffc7a47cca97fc85c3bfc07af438ebc06917.

2026-11-28T12:13:02Z  Running the package self-test at prime 67108777.

2026-11-28T12:13:02Z  In /home/us13/i8theta-s3p4/package-v1.1, ran python3 i8theta.py selftest. Output: SELFTEST-67108777.txt.

2026-11-28T12:13:07Z  Controller STOP is present. Completed units are preserved.

2026-11-28T12:14:27Z  STOP confirmed. Ubuntu was reported Stopped by wsl.exe --list --verbose; all fourth-prime Linux processes have exited. Zero production units, zero worker errors. Shared STOP SHA256 77014aecd97b6959ac50ea4087a37e333dac1996497155d690d08d412a92f090. Controller message follows.

    STOP from the controller, 28 Nov 2026 12:14Z: planned computer restart (memory pressure) after the p3 readout passed. Do not start p4 now. After the reboot the controller removes this file and the runner relaunches p4/operator-s3p4.py (gate re-evaluated; units preserved).

The fourth-prime launcher remains available for the controller's post-reboot procedure. Relaunch uses the command above and repeats the gate and self-test.

2026-11-28T14:04:43Z  Controller authorized removal of the planned-restart STOP in this chat. Removed work/s3-run-p345/STOP after verifying SHA256 77014aecd97b6959ac50ea4087a37e333dac1996497155d690d08d412a92f090.

2026-11-28T14:04:43Z  Rechecking the sealed P4 launcher, rerunning its gate and self-test in the same Ubuntu directory, and preserving the existing unit directory. Ubuntu launch script:

```bash
set -euo pipefail
base=/home/us13/i8theta-s3p4
cd -- "$base"
printf '%s  operator-s3p4.py\n' 'a0e2a392952c4f533c0e56f6bc5fd826f74374ee4e36a29fdd130b33fc5f39e0' | sha256sum --check --strict --status -
sock="$base/tmp/tmux.sock"
if tmux -S "$sock" has-session -t '=i8-s3p4' 2>/dev/null; then
    printf 'existing '
else
    tmux -S "$sock" new-session -d -s i8-s3p4 -c "$base" 'exec python3 -Bu operator-s3p4.py'
    printf 'started '
fi
tmux -S "$sock" display-message -p -t i8-s3p4 '#{pane_pid}'
```

Detached tmux session i8-s3p4, pane PID 487, Windows WSL client PID 21424. Client command:

```powershell
wsl.exe --distribution Ubuntu --user us13 --cd /home/us13/i8theta-s3p4 --exec /usr/bin/tail --pid=487 -s 10 -f /dev/null
```

2026-11-28T14:05:23Z  Gate passed. Published third-prime evidence follows.

    P3 state=done, units_completed=6720, total_units=6720, errors=0.
    s3: 6720 of 6720 units present; 967680 canonical placements; 177.7 CPU-hours
    Verified SHA256SUMS-67108819 SHA256 a4ed5f00bf96b6785e331c60bfaa4c6a08065c2623d5ca65b59d3b9c3e888498
    87db15558f88429a9461f96f98b6972a89a92af0da9ca618d9730a442427e610  s3_result_67108819.json
    e1b3e9c3e785d86e288aeca6f1388e3a630de29a6ebf0c0f22a05b382347e23e  COLLECT-67108819.txt
    d97dc2773cf82e3db571dad7ce633c511af8c84901c8e9948841aa0b34875760  READOUT-67108819.txt
    833c7fbf078cf3011d120453e18426a13d479c9519061242e7887e494082b9db  READOUT-67108819.json
    c9f04d055a0989b32313fcb5cf1ad90d6e6110140d3f457b48bc6df3e0ad352e  S3-67108819-o2.tar.gz
    e676984d469333241c819b8728a0710159605d42566d2a702c0ceaef2eaf37ef  RUN-INFO-67108819.json
    shapes present: 166, 256, 346, 355, 445; orientations [2]; hypotheses tested: 16; prime 67108819
    ONE ORIENTATION ONLY: read as A = +X[2]/4. Right only if the sum of the two orientations lies in D(J) (see the readout of a run with both).
    eps -1  signs +166 +256 +346 +355 +445 : PASS, conditions satisfied 32 of 32; c = 26869742, b^3 = -c = 40239077 (mod p)
    Readout JSON: {"c": 26869742, "complete": true, "eps": -1, "orientation_relation": null, "orientations": [2], "package_version": "1.1", "passing_hypotheses": 1, "prime": 67108819, "signs": {"166": 1, "256": 1, "346": 1, "355": 1, "445": 1}, "what": "I8 readout"}
    Shared work/s3-run-p345/STOP absent. Third-prime operator, launcher and workers exited; matching PIDs: [].

2026-11-28T14:05:24Z  Verifying the sealed staging inventory before copying the package.

2026-11-28T14:05:24Z  In /mnt/c/Users/us13/Dropbox/nLab materials/I8-workspace/work/s3-run-p345/staging, ran nice -n 19 taskset -c 0 sha256sum -c '/mnt/c/Users/us13/Dropbox/nLab materials/I8-workspace/work/char0/outbox/PREP-staging-2.sha256'. Output: STAGING-INTEGRITY.txt.

2026-11-28T14:05:56Z  35 sealed package files verified on the Ubuntu copy. detector_67108777.npz 045c17f67679ae88b9b6533cd7e6bc3665f0cf7187cc9b894335c77427c0e120; golden_67108777.json 89df479c1e03d0a0c2f8983a5293ffc7a47cca97fc85c3bfc07af438ebc06917.

2026-11-28T14:05:57Z  Running the package self-test at prime 67108777.

2026-11-28T14:05:57Z  In /home/us13/i8theta-s3p4/package-v1.1, ran python3 i8theta.py selftest. Output: SELFTEST-67108777.txt.

2026-11-28T14:11:45Z  package version 1.1, prime 67108777; SELFTEST PASSED. All copied sealed files verified again.

2026-11-28T14:11:46Z  Starting prime 67108777 in /home/us13/i8theta-s3p4/OUT-67108777-o2, orientation 2, five workers, nice 0, SCHED_OTHER. Thread limits {'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1', 'MKL_NUM_THREADS': '1'}.

2026-11-28T14:11:46Z  In /home/us13/i8theta-s3p4/package-v1.1, ran python3 run_all.py --orientations 2 --workers 5 --out /home/us13/i8theta-s3p4/OUT-67108777-o2. Output: RUN-OUTPUT.log.

2026-11-28T14:11:56Z  0/6720 units saved; 5 active workers. Worker errors: 0.

2026-11-28T14:12:52Z  0/6720 units saved; 5 active workers. 4.23 placements/s. 63.5 hours remaining. Worker errors: 0.

2026-11-28T14:22:46Z  2/6720 units saved; 5 active workers. 3.87 placements/s. 69.2 hours remaining. Worker errors: 0.

2026-11-28T14:32:40Z  28/6720 units saved; 5 active workers. 4.42 placements/s. 60.6 hours remaining. Worker errors: 0.

2026-11-28T14:42:34Z  33/6720 units saved; 5 active workers. 4.74 placements/s. 56.3 hours remaining. Worker errors: 0.

2026-11-28T14:52:27Z  60/6720 units saved; 5 active workers. 4.38 placements/s. 60.7 hours remaining. Worker errors: 0.

2026-11-28T15:02:20Z  64/6720 units saved; 5 active workers. 4.09 placements/s. 64.9 hours remaining. Worker errors: 0.

2026-11-28T15:12:14Z  90/6720 units saved; 5 active workers. 4.21 placements/s. 62.9 hours remaining. Worker errors: 0.

2026-11-28T15:22:08Z  94/6720 units saved; 5 active workers. 4.00 placements/s. 66.0 hours remaining. Worker errors: 0.

2026-11-28T15:32:02Z  120/6720 units saved; 5 active workers. 4.29 placements/s. 61.4 hours remaining. Worker errors: 0.

2026-11-28T15:41:56Z  124/6720 units saved; 5 active workers. 3.34 placements/s. 78.7 hours remaining. Worker errors: 0.

2026-11-28T15:51:50Z  150/6720 units saved; 5 active workers. 4.09 placements/s. 64.1 hours remaining. Worker errors: 0.

2026-11-28T16:01:43Z  156/6720 units saved; 5 active workers. 4.04 placements/s. 64.7 hours remaining. Worker errors: 0.

2026-11-28T16:11:37Z  180/6720 units saved; 5 active workers. 4.43 placements/s. 58.8 hours remaining. Worker errors: 0.

2026-11-28T16:21:30Z  206/6720 units saved; 5 active workers. 3.85 placements/s. 67.5 hours remaining. Worker errors: 0.

2026-11-28T16:31:23Z  214/6720 units saved; 5 active workers. 4.69 placements/s. 55.3 hours remaining. Worker errors: 0.

2026-11-28T16:41:17Z  240/6720 units saved; 5 active workers. 4.97 placements/s. 52.0 hours remaining. Worker errors: 0.

2026-11-28T16:51:10Z  269/6720 units saved; 5 active workers. 5.55 placements/s. 46.4 hours remaining. Worker errors: 0.

2026-11-28T17:01:03Z  279/6720 units saved; 5 active workers. 4.92 placements/s. 52.2 hours remaining. Worker errors: 0.

2026-11-28T17:10:56Z  304/6720 units saved; 5 active workers. 5.60 placements/s. 45.7 hours remaining. Worker errors: 0.

2026-11-28T17:20:50Z  329/6720 units saved; 5 active workers. 4.37 placements/s. 58.5 hours remaining. Worker errors: 0.

2026-11-28T17:30:44Z  339/6720 units saved; 5 active workers. 4.05 placements/s. 62.8 hours remaining. Worker errors: 0.

2026-11-28T17:40:38Z  360/6720 units saved; 5 active workers. 4.46 placements/s. 56.9 hours remaining. Worker errors: 0.

2026-11-28T17:50:31Z  389/6720 units saved; 5 active workers. 4.56 placements/s. 55.5 hours remaining. Worker errors: 0.

2026-11-28T18:00:25Z  418/6720 units saved; 5 active workers. 4.11 placements/s. 61.3 hours remaining. Worker errors: 0.

2026-11-28T18:10:19Z  424/6720 units saved; 5 active workers. 3.82 placements/s. 65.8 hours remaining. Worker errors: 0.

2026-11-28T18:20:12Z  450/6720 units saved; 5 active workers. 4.46 placements/s. 56.2 hours remaining. Worker errors: 0.

2026-11-28T18:30:05Z  480/6720 units saved; 5 active workers. 5.91 placements/s. 42.3 hours remaining. Worker errors: 0.

2026-11-28T18:39:58Z  512/6720 units saved; 5 active workers. 6.59 placements/s. 37.8 hours remaining. Worker errors: 0.

2026-11-28T18:49:50Z  547/6720 units saved; 5 active workers. 7.97 placements/s. 31.1 hours remaining. Worker errors: 0.

2026-11-28T18:59:43Z  582/6720 units saved; 5 active workers. 6.72 placements/s. 36.7 hours remaining. Worker errors: 0.

2026-11-28T19:09:35Z  630/6720 units saved; 5 active workers. 6.83 placements/s. 35.9 hours remaining. Worker errors: 0.

2026-11-28T19:19:27Z  661/6720 units saved; 5 active workers. 6.90 placements/s. 35.4 hours remaining. Worker errors: 0.

2026-11-28T19:29:20Z  694/6720 units saved; 5 active workers. 6.04 placements/s. 40.2 hours remaining. Worker errors: 0.

2026-11-28T19:39:13Z  731/6720 units saved; 5 active workers. 6.43 placements/s. 37.7 hours remaining. Worker errors: 0.

2026-11-28T19:49:06Z  766/6720 units saved; 5 active workers. 5.40 placements/s. 44.7 hours remaining. Worker errors: 0.

2026-11-28T19:58:59Z  810/6720 units saved; 5 active workers. 5.57 placements/s. 43.2 hours remaining. Worker errors: 0.

2026-11-28T20:08:52Z  840/6720 units saved; 5 active workers. 5.46 placements/s. 43.8 hours remaining. Worker errors: 0.

2026-11-28T20:18:44Z  902/6720 units saved; 5 active workers. 10.26 placements/s. 23.2 hours remaining. Worker errors: 0.

2026-11-28T20:28:37Z  964/6720 units saved; 5 active workers. 9.30 placements/s. 25.4 hours remaining. Worker errors: 0.

2026-11-28T20:38:28Z  987/6720 units saved; 5 active workers. 8.36 placements/s. 28.1 hours remaining. Worker errors: 0.

2026-11-28T20:48:20Z  1006/6720 units saved; 5 active workers. 7.72 placements/s. 30.3 hours remaining. Worker errors: 0.

2026-11-28T20:58:12Z  1025/6720 units saved; 5 active workers. 8.29 placements/s. 28.0 hours remaining. Worker errors: 0.

2026-11-28T21:08:04Z  1046/6720 units saved; 5 active workers. 8.07 placements/s. 28.6 hours remaining. Worker errors: 0.

2026-11-28T21:17:56Z  1066/6720 units saved; 5 active workers. 8.10 placements/s. 28.3 hours remaining. Worker errors: 0.

2026-11-28T21:27:48Z  1085/6720 units saved; 5 active workers. 8.01 placements/s. 28.5 hours remaining. Worker errors: 0.

2026-11-28T21:37:40Z  1103/6720 units saved; 5 active workers. 7.65 placements/s. 29.7 hours remaining. Worker errors: 0.

2026-11-28T21:47:32Z  1124/6720 units saved; 5 active workers. 7.57 placements/s. 29.9 hours remaining. Worker errors: 0.

2026-11-28T21:57:24Z  1143/6720 units saved; 5 active workers. 7.81 placements/s. 28.7 hours remaining. Worker errors: 0.

2026-11-28T22:07:16Z  1162/6720 units saved; 5 active workers. 8.20 placements/s. 27.2 hours remaining. Worker errors: 0.

2026-11-28T22:17:08Z  1181/6720 units saved; 5 active workers. 7.97 placements/s. 27.8 hours remaining. Worker errors: 0.

2026-11-28T22:27:00Z  1199/6720 units saved; 5 active workers. 7.74 placements/s. 28.5 hours remaining. Worker errors: 0.

2026-11-28T22:36:52Z  1222/6720 units saved; 5 active workers. 8.22 placements/s. 26.7 hours remaining. Worker errors: 0.

2026-11-28T22:46:44Z  1241/6720 units saved; 5 active workers. 8.07 placements/s. 27.0 hours remaining. Worker errors: 0.

2026-11-28T22:56:36Z  1259/6720 units saved; 5 active workers. 8.23 placements/s. 26.3 hours remaining. Worker errors: 0.

2026-11-28T23:06:28Z  1282/6720 units saved; 5 active workers. 8.24 placements/s. 26.1 hours remaining. Worker errors: 0.

2026-11-28T23:16:20Z  1301/6720 units saved; 5 active workers. 8.04 placements/s. 26.6 hours remaining. Worker errors: 0.

2026-11-28T23:26:12Z  1319/6720 units saved; 5 active workers. 7.91 placements/s. 26.9 hours remaining. Worker errors: 0.

2026-11-28T23:36:04Z  1340/6720 units saved; 5 active workers. 7.86 placements/s. 26.9 hours remaining. Worker errors: 0.

2026-11-28T23:45:56Z  1360/6720 units saved; 5 active workers. 7.97 placements/s. 26.4 hours remaining. Worker errors: 0.

2026-11-28T23:55:48Z  1378/6720 units saved; 5 active workers. 8.07 placements/s. 25.9 hours remaining. Worker errors: 0.

2026-11-29T00:05:40Z  1400/6720 units saved; 5 active workers. 8.10 placements/s. 25.6 hours remaining. Worker errors: 0.

2026-11-29T00:15:32Z  1420/6720 units saved; 5 active workers. 7.91 placements/s. 26.1 hours remaining. Worker errors: 0.

2026-11-29T00:25:24Z  1438/6720 units saved; 5 active workers. 7.92 placements/s. 25.9 hours remaining. Worker errors: 0.

2026-11-29T00:35:16Z  1457/6720 units saved; 5 active workers. 7.81 placements/s. 26.0 hours remaining. Worker errors: 0.

2026-11-29T00:45:08Z  1479/6720 units saved; 5 active workers. 8.03 placements/s. 25.2 hours remaining. Worker errors: 0.

2026-11-29T00:55:00Z  1498/6720 units saved; 5 active workers. 9.14 placements/s. 22.0 hours remaining. Worker errors: 0.

2026-11-29T01:04:53Z  1522/6720 units saved; 5 active workers. 9.20 placements/s. 21.7 hours remaining. Worker errors: 0.

2026-11-29T01:14:44Z  1541/6720 units saved; 5 active workers. 7.81 placements/s. 25.3 hours remaining. Worker errors: 0.

2026-11-29T01:24:36Z  1558/6720 units saved; 5 active workers. 7.37 placements/s. 26.7 hours remaining. Worker errors: 0.

2026-11-29T01:34:28Z  1577/6720 units saved; 5 active workers. 7.04 placements/s. 27.8 hours remaining. Worker errors: 0.

2026-11-29T01:44:20Z  1595/6720 units saved; 5 active workers. 7.39 placements/s. 26.3 hours remaining. Worker errors: 0.

2026-11-29T01:54:12Z  1616/6720 units saved; 5 active workers. 8.09 placements/s. 23.8 hours remaining. Worker errors: 0.

2026-11-29T02:04:03Z  1635/6720 units saved; 5 active workers. 8.04 placements/s. 23.8 hours remaining. Worker errors: 0.

2026-11-29T02:13:55Z  1654/6720 units saved; 5 active workers. 7.76 placements/s. 24.5 hours remaining. Worker errors: 0.

2026-11-29T02:23:47Z  1673/6720 units saved; 5 active workers. 8.01 placements/s. 23.6 hours remaining. Worker errors: 0.

2026-11-29T02:33:39Z  1695/6720 units saved; 5 active workers. 7.97 placements/s. 23.6 hours remaining. Worker errors: 0.

2026-11-29T02:43:30Z  1714/6720 units saved; 5 active workers. 8.18 placements/s. 22.8 hours remaining. Worker errors: 0.

2026-11-29T02:53:22Z  1744/6720 units saved; 5 active workers. 14.15 placements/s. 13.0 hours remaining. Worker errors: 0.

2026-11-29T03:03:14Z  1787/6720 units saved; 5 active workers. 17.65 placements/s. 10.3 hours remaining. Worker errors: 0.

2026-11-29T03:13:05Z  1827/6720 units saved; 5 active workers. 15.45 placements/s. 11.6 hours remaining. Worker errors: 0.

2026-11-29T03:22:57Z  1853/6720 units saved; 5 active workers. 10.98 placements/s. 16.1 hours remaining. Worker errors: 0.

2026-11-29T03:32:48Z  1882/6720 units saved; 5 active workers. 11.15 placements/s. 15.7 hours remaining. Worker errors: 0.

2026-11-29T03:42:40Z  1910/6720 units saved; 5 active workers. 11.16 placements/s. 15.5 hours remaining. Worker errors: 0.

2026-11-29T03:52:32Z  1934/6720 units saved; 5 active workers. 8.92 placements/s. 19.3 hours remaining. Worker errors: 0.

2026-11-29T04:02:24Z  1956/6720 units saved; 5 active workers. 9.03 placements/s. 18.9 hours remaining. Worker errors: 0.

2026-11-29T04:12:15Z  1977/6720 units saved; 5 active workers. 9.11 placements/s. 18.5 hours remaining. Worker errors: 0.

2026-11-29T04:22:07Z  2000/6720 units saved; 5 active workers. 9.14 placements/s. 18.3 hours remaining. Worker errors: 0.

2026-11-29T04:31:59Z  2024/6720 units saved; 5 active workers. 8.73 placements/s. 19.0 hours remaining. Worker errors: 0.

2026-11-29T04:41:51Z  2043/6720 units saved; 5 active workers. 8.32 placements/s. 19.8 hours remaining. Worker errors: 0.

2026-11-29T04:51:42Z  2064/6720 units saved; 5 active workers. 8.51 placements/s. 19.2 hours remaining. Worker errors: 0.

2026-11-29T05:01:34Z  2093/6720 units saved; 5 active workers. 11.02 placements/s. 14.6 hours remaining. Worker errors: 0.

2026-11-29T05:11:26Z  2115/6720 units saved; 5 active workers. 8.96 placements/s. 17.8 hours remaining. Worker errors: 0.

2026-11-29T05:21:18Z  2136/6720 units saved; 5 active workers. 8.61 placements/s. 18.4 hours remaining. Worker errors: 0.

2026-11-29T05:31:09Z  2157/6720 units saved; 5 active workers. 8.59 placements/s. 18.3 hours remaining. Worker errors: 0.

2026-11-29T05:41:01Z  2181/6720 units saved; 5 active workers. 9.29 placements/s. 16.7 hours remaining. Worker errors: 0.

2026-11-29T05:50:53Z  2204/6720 units saved; 5 active workers. 9.19 placements/s. 16.7 hours remaining. Worker errors: 0.

2026-11-29T06:00:45Z  2225/6720 units saved; 5 active workers. 8.59 placements/s. 17.7 hours remaining. Worker errors: 0.

2026-11-29T06:10:36Z  2246/6720 units saved; 5 active workers. 8.48 placements/s. 17.8 hours remaining. Worker errors: 0.

2026-11-29T06:20:28Z  2274/6720 units saved; 5 active workers. 12.52 placements/s. 11.9 hours remaining. Worker errors: 0.

2026-11-29T06:30:20Z  2297/6720 units saved; 5 active workers. 8.77 placements/s. 16.8 hours remaining. Worker errors: 0.

2026-11-29T06:40:12Z  2319/6720 units saved; 5 active workers. 9.36 placements/s. 15.6 hours remaining. Worker errors: 0.

2026-11-29T06:50:03Z  2342/6720 units saved; 5 active workers. 9.27 placements/s. 15.6 hours remaining. Worker errors: 0.

2026-11-29T06:59:55Z  2361/6720 units saved; 5 active workers. 8.39 placements/s. 17.1 hours remaining. Worker errors: 0.

2026-11-29T07:09:47Z  2384/6720 units saved; 5 active workers. 8.46 placements/s. 16.8 hours remaining. Worker errors: 0.

2026-11-29T07:19:39Z  2408/6720 units saved; 5 active workers. 10.25 placements/s. 13.7 hours remaining. Worker errors: 0.

2026-11-29T07:29:31Z  2432/6720 units saved; 5 active workers. 7.51 placements/s. 18.5 hours remaining. Worker errors: 0.

2026-11-29T07:39:24Z  2448/6720 units saved; 5 active workers. 7.23 placements/s. 19.0 hours remaining. Worker errors: 0.

2026-11-29T07:49:17Z  2462/6720 units saved; 5 active workers. 4.54 placements/s. 30.1 hours remaining. Worker errors: 0.

2026-11-29T07:59:10Z  2474/6720 units saved; 5 active workers. 5.52 placements/s. 24.6 hours remaining. Worker errors: 0.

2026-11-29T08:09:03Z  2487/6720 units saved; 5 active workers. 5.38 placements/s. 25.1 hours remaining. Worker errors: 0.

2026-11-29T08:18:56Z  2502/6720 units saved; 5 active workers. 5.92 placements/s. 22.6 hours remaining. Worker errors: 0.

2026-11-29T08:28:48Z  2514/6720 units saved; 5 active workers. 5.31 placements/s. 25.0 hours remaining. Worker errors: 0.

2026-11-29T08:38:41Z  2529/6720 units saved; 5 active workers. 5.68 placements/s. 23.3 hours remaining. Worker errors: 0.

2026-11-29T08:48:34Z  2541/6720 units saved; 5 active workers. 5.45 placements/s. 24.1 hours remaining. Worker errors: 0.

2026-11-29T08:58:27Z  2561/6720 units saved; 5 active workers. 8.59 placements/s. 15.1 hours remaining. Worker errors: 0.

2026-11-29T09:08:19Z  2586/6720 units saved; 5 active workers. 9.14 placements/s. 14.0 hours remaining. Worker errors: 0.

2026-11-29T09:18:10Z  2610/6720 units saved; 5 active workers. 10.98 placements/s. 11.5 hours remaining. Worker errors: 0.

2026-11-29T09:28:02Z  2637/6720 units saved; 5 active workers. 9.95 placements/s. 12.6 hours remaining. Worker errors: 0.

2026-11-29T09:37:53Z  2669/6720 units saved; 5 active workers. 13.28 placements/s. 9.3 hours remaining. Worker errors: 0.

2026-11-29T09:47:45Z  2691/6720 units saved; 5 active workers. 9.85 placements/s. 12.3 hours remaining. Worker errors: 0.

2026-11-29T09:57:37Z  2720/6720 units saved; 5 active workers. 10.87 placements/s. 11.0 hours remaining. Worker errors: 0.

2026-11-29T10:07:28Z  2745/6720 units saved; 5 active workers. 9.33 placements/s. 12.6 hours remaining. Worker errors: 0.

2026-11-29T10:17:21Z  2762/6720 units saved; 5 active workers. 5.22 placements/s. 22.3 hours remaining. Worker errors: 0.

2026-11-29T10:27:15Z  2772/6720 units saved; 5 active workers. 3.54 placements/s. 32.8 hours remaining. Worker errors: 0.

2026-11-29T10:37:07Z  2784/6720 units saved; 5 active workers. 4.85 placements/s. 23.7 hours remaining. Worker errors: 0.

2026-11-29T10:47:00Z  2801/6720 units saved; 5 active workers. 6.90 placements/s. 16.5 hours remaining. Worker errors: 0.

2026-11-29T10:56:52Z  2813/6720 units saved; 5 active workers. 4.66 placements/s. 24.3 hours remaining. Worker errors: 0.

2026-11-29T11:06:45Z  2826/6720 units saved; 5 active workers. 4.63 placements/s. 24.3 hours remaining. Worker errors: 0.

2026-11-29T11:16:37Z  2840/6720 units saved; 5 active workers. 6.69 placements/s. 16.7 hours remaining. Worker errors: 0.

2026-11-29T11:26:30Z  2856/6720 units saved; 5 active workers. 6.25 placements/s. 17.6 hours remaining. Worker errors: 0.

2026-11-29T11:36:22Z  2868/6720 units saved; 5 active workers. 4.77 placements/s. 22.9 hours remaining. Worker errors: 0.

2026-11-29T11:46:15Z  2882/6720 units saved; 5 active workers. 5.10 placements/s. 21.3 hours remaining. Worker errors: 0.

2026-11-29T11:56:08Z  2913/6720 units saved; 5 active workers. 5.35 placements/s. 20.2 hours remaining. Worker errors: 0.

2026-11-29T12:06:00Z  2951/6720 units saved; 5 active workers. 5.75 placements/s. 18.6 hours remaining. Worker errors: 0.

2026-11-29T12:15:53Z  2984/6720 units saved; 5 active workers. 5.29 placements/s. 20.1 hours remaining. Worker errors: 0.

2026-11-29T12:25:46Z  3014/6720 units saved; 5 active workers. 5.26 placements/s. 20.0 hours remaining. Worker errors: 0.

2026-11-29T12:35:39Z  3047/6720 units saved; 5 active workers. 5.20 placements/s. 20.0 hours remaining. Worker errors: 0.

2026-11-29T12:45:32Z  3087/6720 units saved; 5 active workers. 6.89 placements/s. 15.0 hours remaining. Worker errors: 0.

2026-11-29T12:55:24Z  3128/6720 units saved; 5 active workers. 7.66 placements/s. 13.3 hours remaining. Worker errors: 0.

2026-11-29T13:05:16Z  3188/6720 units saved; 5 active workers. 11.15 placements/s. 9.0 hours remaining. Worker errors: 0.

2026-11-29T13:15:07Z  3272/6720 units saved; 5 active workers. 11.49 placements/s. 8.6 hours remaining. Worker errors: 0.

2026-11-29T13:25:00Z  3302/6720 units saved; 5 active workers. 4.69 placements/s. 20.8 hours remaining. Worker errors: 0.

2026-11-29T13:34:53Z  3335/6720 units saved; 5 active workers. 5.10 placements/s. 19.0 hours remaining. Worker errors: 0.

2026-11-29T13:44:46Z  3368/6720 units saved; 5 active workers. 4.66 placements/s. 20.6 hours remaining. Worker errors: 0.

2026-11-29T13:54:39Z  3393/6720 units saved; 5 active workers. 4.69 placements/s. 20.3 hours remaining. Worker errors: 0.

2026-11-29T14:04:32Z  3423/6720 units saved; 5 active workers. 5.25 placements/s. 18.0 hours remaining. Worker errors: 0.

2026-11-29T14:14:25Z  3461/6720 units saved; 5 active workers. 5.25 placements/s. 17.8 hours remaining. Worker errors: 0.

2026-11-29T14:24:18Z  3489/6720 units saved; 5 active workers. 4.77 placements/s. 19.4 hours remaining. Worker errors: 0.

2026-11-29T14:34:11Z  3513/6720 units saved; 5 active workers. 5.04 placements/s. 18.2 hours remaining. Worker errors: 0.

2026-11-29T14:44:04Z  3548/6720 units saved; 5 active workers. 4.58 placements/s. 19.9 hours remaining. Worker errors: 0.

2026-11-29T14:53:57Z  3599/6720 units saved; 5 active workers. 8.09 placements/s. 11.1 hours remaining. Worker errors: 0.

2026-11-29T15:03:50Z  3638/6720 units saved; 5 active workers. 6.84 placements/s. 12.9 hours remaining. Worker errors: 0.

2026-11-29T15:13:43Z  3671/6720 units saved; 5 active workers. 5.76 placements/s. 15.2 hours remaining. Worker errors: 0.

2026-11-29T15:23:36Z  3704/6720 units saved; 5 active workers. 5.47 placements/s. 15.9 hours remaining. Worker errors: 0.

2026-11-29T15:33:29Z  3746/6720 units saved; 5 active workers. 5.54 placements/s. 15.5 hours remaining. Worker errors: 0.

2026-11-29T15:43:22Z  3773/6720 units saved; 5 active workers. 4.55 placements/s. 18.7 hours remaining. Worker errors: 0.

2026-11-29T15:53:15Z  3800/6720 units saved; 5 active workers. 4.75 placements/s. 17.7 hours remaining. Worker errors: 0.

2026-11-29T16:03:08Z  3830/6720 units saved; 5 active workers. 4.72 placements/s. 17.7 hours remaining. Worker errors: 0.

2026-11-29T16:13:01Z  3875/6720 units saved; 5 active workers. 8.70 placements/s. 9.4 hours remaining. Worker errors: 0.

2026-11-29T16:22:54Z  3923/6720 units saved; 5 active workers. 7.17 placements/s. 11.3 hours remaining. Worker errors: 0.

2026-11-29T16:32:47Z  3959/6720 units saved; 5 active workers. 5.18 placements/s. 15.4 hours remaining. Worker errors: 0.

2026-11-29T16:42:40Z  3992/6720 units saved; 5 active workers. 5.70 placements/s. 13.9 hours remaining. Worker errors: 0.

2026-11-29T16:52:33Z  4025/6720 units saved; 5 active workers. 5.11 placements/s. 15.3 hours remaining. Worker errors: 0.

2026-11-29T17:02:26Z  4055/6720 units saved; 5 active workers. 4.94 placements/s. 15.7 hours remaining. Worker errors: 0.

2026-11-29T17:12:19Z  4088/6720 units saved; 5 active workers. 5.78 placements/s. 13.2 hours remaining. Worker errors: 0.

2026-11-29T17:22:11Z  4151/6720 units saved; 5 active workers. 11.23 placements/s. 6.7 hours remaining. Worker errors: 0.

2026-11-29T17:32:03Z  4232/6720 units saved; 5 active workers. 11.21 placements/s. 6.5 hours remaining. Worker errors: 0.

2026-11-29T17:41:55Z  4269/6720 units saved; 5 active workers. 5.30 placements/s. 13.5 hours remaining. Worker errors: 0.

2026-11-29T17:51:48Z  4301/6720 units saved; 5 active workers. 4.85 placements/s. 14.6 hours remaining. Worker errors: 0.

2026-11-29T18:01:41Z  4340/6720 units saved; 5 active workers. 7.04 placements/s. 9.9 hours remaining. Worker errors: 0.

2026-11-29T18:11:34Z  4391/6720 units saved; 5 active workers. 7.78 placements/s. 8.8 hours remaining. Worker errors: 0.

2026-11-29T18:21:27Z  4425/6720 units saved; 5 active workers. 5.80 placements/s. 11.6 hours remaining. Worker errors: 0.

2026-11-29T18:31:20Z  4463/6720 units saved; 5 active workers. 4.95 placements/s. 13.5 hours remaining. Worker errors: 0.

2026-11-29T18:41:13Z  4520/6720 units saved; 5 active workers. 8.80 placements/s. 7.4 hours remaining. Worker errors: 0.

2026-11-29T18:51:06Z  4568/6720 units saved; 5 active workers. 9.02 placements/s. 7.1 hours remaining. Worker errors: 0.

2026-11-29T19:00:58Z  4628/6720 units saved; 5 active workers. 10.80 placements/s. 5.8 hours remaining. Worker errors: 0.

2026-11-29T19:10:50Z  4689/6720 units saved; 5 active workers. 8.94 placements/s. 6.8 hours remaining. Worker errors: 0.

2026-11-29T19:20:41Z  4757/6720 units saved; 5 active workers. 10.97 placements/s. 5.4 hours remaining. Worker errors: 0.

2026-11-29T19:30:33Z  4806/6720 units saved; 5 active workers. 9.22 placements/s. 6.2 hours remaining. Worker errors: 0.

2026-11-29T19:40:25Z  4834/6720 units saved; 5 active workers. 9.19 placements/s. 6.1 hours remaining. Worker errors: 0.

2026-11-29T19:50:17Z  4858/6720 units saved; 5 active workers. 8.55 placements/s. 6.4 hours remaining. Worker errors: 0.

2026-11-29T20:00:09Z  4884/6720 units saved; 5 active workers. 9.28 placements/s. 5.7 hours remaining. Worker errors: 0.

2026-11-29T20:10:01Z  4914/6720 units saved; 5 active workers. 10.20 placements/s. 5.0 hours remaining. Worker errors: 0.

2026-11-29T20:19:53Z  4942/6720 units saved; 5 active workers. 9.39 placements/s. 5.3 hours remaining. Worker errors: 0.

2026-11-29T20:29:45Z  4974/6720 units saved; 5 active workers. 9.21 placements/s. 5.2 hours remaining. Worker errors: 0.

2026-11-29T20:39:37Z  5000/6720 units saved; 5 active workers. 8.91 placements/s. 5.2 hours remaining. Worker errors: 0.

2026-11-29T20:49:29Z  5032/6720 units saved; 5 active workers. 9.28 placements/s. 4.9 hours remaining. Worker errors: 0.

2026-11-29T20:59:21Z  5066/6720 units saved; 5 active workers. 11.53 placements/s. 3.8 hours remaining. Worker errors: 0.

2026-11-29T21:09:13Z  5096/6720 units saved; 5 active workers. 9.50 placements/s. 4.4 hours remaining. Worker errors: 0.

2026-11-29T21:19:05Z  5130/6720 units saved; 5 active workers. 9.45 placements/s. 4.3 hours remaining. Worker errors: 0.

2026-11-29T21:28:57Z  5170/6720 units saved; 5 active workers. 10.33 placements/s. 3.8 hours remaining. Worker errors: 0.

2026-11-29T21:38:49Z  5206/6720 units saved; 5 active workers. 9.84 placements/s. 3.8 hours remaining. Worker errors: 0.

2026-11-29T21:48:41Z  5242/6720 units saved; 5 active workers. 9.53 placements/s. 3.7 hours remaining. Worker errors: 0.

2026-11-29T21:58:33Z  5280/6720 units saved; 5 active workers. 10.12 placements/s. 3.4 hours remaining. Worker errors: 0.

2026-11-29T22:08:25Z  5316/6720 units saved; 5 active workers. 8.68 placements/s. 3.7 hours remaining. Worker errors: 0.

2026-11-29T22:18:17Z  5352/6720 units saved; 5 active workers. 8.93 placements/s. 3.5 hours remaining. Worker errors: 0.

2026-11-29T22:28:09Z  5388/6720 units saved; 5 active workers. 9.08 placements/s. 3.3 hours remaining. Worker errors: 0.

2026-11-29T22:38:01Z  5422/6720 units saved; 5 active workers. 9.04 placements/s. 3.1 hours remaining. Worker errors: 0.

2026-11-29T22:47:53Z  5454/6720 units saved; 5 active workers. 9.23 placements/s. 2.9 hours remaining. Worker errors: 0.

2026-11-29T22:57:45Z  5484/6720 units saved; 5 active workers. 9.66 placements/s. 2.6 hours remaining. Worker errors: 0.

2026-11-29T23:07:37Z  5522/6720 units saved; 5 active workers. 9.42 placements/s. 2.5 hours remaining. Worker errors: 0.

2026-11-29T23:17:29Z  5556/6720 units saved; 5 active workers. 9.13 placements/s. 2.4 hours remaining. Worker errors: 0.

2026-11-29T23:27:21Z  5592/6720 units saved; 5 active workers. 9.21 placements/s. 2.2 hours remaining. Worker errors: 0.

2026-11-29T23:37:13Z  5628/6720 units saved; 5 active workers. 9.74 placements/s. 1.9 hours remaining. Worker errors: 0.

2026-11-29T23:47:05Z  5670/6720 units saved; 5 active workers. 9.62 placements/s. 1.8 hours remaining. Worker errors: 0.

2026-11-29T23:56:57Z  5710/6720 units saved; 5 active workers. 9.33 placements/s. 1.7 hours remaining. Worker errors: 0.

2026-11-30T00:06:49Z  5758/6720 units saved; 5 active workers. 10.15 placements/s. 1.4 hours remaining. Worker errors: 0.

2026-11-30T00:16:41Z  5808/6720 units saved; 5 active workers. 10.29 placements/s. 1.2 hours remaining. Worker errors: 0.

2026-11-30T00:26:33Z  5858/6720 units saved; 5 active workers. 10.30 placements/s. 1.0 hours remaining. Worker errors: 0.

2026-11-30T00:36:25Z  5902/6720 units saved; 5 active workers. 8.62 placements/s. 1.1 hours remaining. Worker errors: 0.

2026-11-30T00:46:17Z  5950/6720 units saved; 5 active workers. 8.83 placements/s. 0.9 hours remaining. Worker errors: 0.

2026-11-30T00:56:09Z  6034/6720 units saved; 5 active workers. 9.97 placements/s. 0.6 hours remaining. Worker errors: 0.

2026-11-30T01:06:01Z  6140/6720 units saved; 5 active workers. 9.97 placements/s. 0.5 hours remaining. Worker errors: 0.

2026-11-30T01:15:53Z  6252/6720 units saved; 5 active workers. 8.75 placements/s. 0.4 hours remaining. Worker errors: 0.

2026-11-30T01:25:45Z  6374/6720 units saved; 5 active workers. 10.13 placements/s. 0.2 hours remaining. Worker errors: 0.

2026-11-30T01:35:37Z  All 6720 units saved. Collecting all raw per-shape arrays and reading out prime 67108777.

2026-11-30T01:35:37Z  In /home/us13/i8theta-s3p4/package-v1.1, ran python3 i8theta.py collect s3 /home/us13/i8theta-s3p4/OUT-67108777-o2. Output: COLLECT-67108777.txt.

2026-11-30T01:35:41Z  s3: 6720 of 6720 units present; 967680 canonical placements; 176.9 CPU-hours Five complete raw arrays verified.

2026-11-30T01:35:41Z  In /home/us13/i8theta-s3p4/package-v1.1, ran python3 readout.py /home/us13/i8theta-s3p4/OUT-67108777-o2/s3_result.json --json /home/us13/i8theta-s3p4/READOUT-67108777.json. Output: READOUT-67108777.txt.

2026-11-30T01:35:42Z  In /home/us13/i8theta-s3p4, ran tar -czf /home/us13/i8theta-s3p4/S3-67108777-o2.tar.gz.partial OUT-67108777-o2 operator-s3p4.py GATE-P3.txt STAGING-INTEGRITY.txt SELFTEST-67108777.txt RUN-OUTPUT.log COLLECT-67108777.txt READOUT-67108777.txt READOUT-67108777.json. Output: ARCHIVE-67108777.txt.

2026-11-30T01:35:45Z  67108777: 6720/6720 units, 0 worker errors. Raw s3_result.json SHA256 ea30962e1a1aecd73d0223f7c9fa384ca8cdcc25094e3f59942e6033eea6db7d. Collection archive S3-67108777-o2.tar.gz, SHA256 22af610ccd571881cfd66871092f04d3a092e787acccff24b8aa3691305ed142.
