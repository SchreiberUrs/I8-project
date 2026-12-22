# Running S3 on a Windows notebook: step by step

Strategy agent B, 22 November 2026. For Urs. The run is his decision; this page says how.

**The package to use** is the folder `nLab materials\I8-workspace\work\strategy\agent-B\stages\package\` in your Dropbox, **version 1.0**. The file `VERSION.txt` in it says which version it is; step 4 checks that your copy is that version and is intact.

## What to expect

| | |
|---|---|
| work | 967,680 placements in 6,720 work units; about 175 CPU-hours on the machine where I measured |
| on the notebook (i7-1365U, 12 threads) | **between 1 and 2 days of wall time** *(forecast, not measured; step 6 measures it in 12 minutes)* |
| memory | 0.14 GB per worker measured after five minutes, bounded by about 0.3 GB; the start script asks for 0.6 GB of free memory per worker and reduces the number of workers if there is less |
| disk | under 100 MB |
| interruptions | harmless. Finished work units are files; at most the last 5 to 15 minutes of each worker are redone |

## Why WSL and not native Windows

I chose WSL (Ubuntu inside Windows). The package was written and tested on Linux, WSL is Linux, and it is installed with one command. Native Windows would need a separate C compiler and a build of the kernel that I cannot test from here. The speed is the same: the work is pure computation.

## Steps

**1. Install WSL** (once, about 10 minutes). Right-click the Start button, choose "Terminal (Admin)", and type

    wsl --install -d Ubuntu

Restart Windows when asked. After the restart a window "Ubuntu" opens and asks for a new user name and password; choose any. All commands below are typed in this Ubuntu window.

**2. Install the three programs needed** (once):

    sudo apt update && sudo apt install -y gcc python3 python3-numpy

**3. Copy the package into Ubuntu's own disk.** The folder to copy is, in Windows, `nLab materials\I8-workspace\work\strategy\agent-B\stages\package\` inside your Dropbox folder. From Ubuntu the Windows disk is `/mnt/c`, so the command is (put your Windows user name in place of YOUR-WINDOWS-NAME; if your Dropbox is elsewhere, adapt the beginning):

    cp -r "/mnt/c/Users/YOUR-WINDOWS-NAME/Dropbox/nLab materials/I8-workspace/work/strategy/agent-B/stages/package" ~/i8theta
    cd ~/i8theta

Do not run inside the Dropbox folder: thousands of small files would be synchronized, and that folder is slow from Ubuntu.

**4. Check the version and that the copy is intact:**

    cat VERSION.txt
    sha256sum SHA256SUMS
    sha256sum -c SHA256SUMS

- `VERSION.txt` must say version 1.0.
- The long number printed by the second command must be the one written in `VERSION.txt` (and in `outbox/RESPONSE-015.md`).
- Every line of the third command must end in `OK`.

**5. Build and test** (about 3 minutes):

    python3 i8theta.py selftest
    python3 readout.py --synthetic

The first must end with `package version 1.0; SELFTEST PASSED`. The second must say that 20 of 20 trials were recovered and 0 passed by chance.

**6. Benchmark** (12 minutes; plug in the power first):

    python3 run_all.py --benchmark

It starts one worker per thread, as far as the free memory allows, and prints one line every 30 seconds. At the end it prints `FORECAST for the full S3: … hours`. The forecast uses the speed of the last six minutes, when the machine is warm and has slowed down; the efficiency cores are included because every worker takes the next free unit. Work finished during the benchmark is kept.

**7. The run:**

    python3 run_all.py

One line per minute: speed, per cent done, hours left. Leave the Ubuntu window open.

- **To stop:** press Ctrl-C once.
- **To resume** after a stop, sleep, reboot or a closed window: open Ubuntu and type `cd ~/i8theta && python3 run_all.py`.
- **To use fewer threads** (cooler, quieter, the notebook stays usable): `python3 run_all.py --workers 8`.
- **To look at progress from a second Ubuntu window:** `ls ~/i8theta/OUT/s3_*.npz | wc -l` gives the number of finished units, out of 6720.

**8. Power settings** for the duration of the run:

- power cable plugged in;
- Settings → System → Power: "When plugged in, put my device to sleep after": Never;
- Control Panel → Power Options → "Choose what closing the lid does" → when plugged in: Do nothing;
- put the notebook on a hard surface with free air below it.

If Windows restarts for an update, nothing is lost: do "To resume".

**9. When it says `ALL 6720 WORK UNITS ARE DONE`:**

    python3 i8theta.py collect s3 OUT
    python3 readout.py OUT/s3_result.json | tee OUT/readout.txt
    sha256sum OUT/s3_result.json

`collect` must say `6720 of 6720 units present`. Then copy the results back to the workspace, as one file:

    tar czf i8theta-OUT.tar.gz OUT
    cp i8theta-OUT.tar.gz "/mnt/c/Users/YOUR-WINDOWS-NAME/Dropbox/nLab materials/I8-workspace/work/strategy/agent-B/stages/"

## What the result will say

`readout.txt` ends in one of three ways: exactly one sign hypothesis satisfies the 31 conditions (then it prints `c` and `b³`); none does; or several do. What each means, and what it does not mean, is in `outbox/RESPONSE-007c.md` and `outbox/RESPONSE-012.md`.

## If something goes wrong

- `SELFTEST FAILED`, or a checksum that is not `OK`: stop and send me the output.
- The benchmark forecast is above 3 days: run with what you have, or use a larger machine (`RUN-ON-HPC.md`).
- A worker stops with an error: the text is in `OUT/worker_*.log`. Starting `python3 run_all.py` again continues with the remaining units.
- WSL has less memory than Windows shows (by default half of it). The start script measures what is free inside WSL and chooses the number of workers; its first line says what it chose.
