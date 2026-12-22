# Running S3 on a cluster: requirements and commands

Strategy agent B, 22 November 2026. For Urs. One page. The run is not approved yet; this says what it would need.

## Requirements

| | |
|---|---|
| software | Linux, `gcc`, Python 3.8 or later with `numpy`. Nothing else. No GPU, no MPI |
| total work | about 175 CPU-hours (150 to 200), one core per process, any number of processes |
| memory | 0.5 GB per process measured; ask for 1 GB |
| disk | under 100 MB: 6,720 result files of a few kB, plus the package (0.6 MB) |
| wall time | 64 array tasks: about 3 hours each. 16 tasks: about 11 hours each. Tasks are not equal; allow twice the average |
| network | none during the run |

*(the total: measured kernel × counted placements; the per-task times: forecast from it)*

## Steps

1. Copy the folder `package/` to the cluster. Check it:

       cd package && cat VERSION.txt && sha256sum SHA256SUMS && sha256sum -c SHA256SUMS

   The version must be 1.0, and the SHA256 of `SHA256SUMS` must be the one written in `VERSION.txt`.

2. On a login node, once (it compiles the kernel and takes about three minutes):

       python3 i8theta.py selftest          # must end with: package version 1.0; SELFTEST PASSED
       python3 readout.py --synthetic       # must report 20 of 20 recovered and 0 chance passes

   Do this before submitting, so that the array tasks find the compiled kernel and do not compile at the same time.

3. Submit an array job. Example for SLURM, 64 tasks:

       #!/bin/bash
       #SBATCH --job-name=i8theta
       #SBATCH --array=0-63
       #SBATCH --ntasks=1
       #SBATCH --cpus-per-task=1
       #SBATCH --mem=1G
       #SBATCH --time=08:00:00
       #SBATCH --output=logs/i8theta_%a.log
       cd $SLURM_SUBMIT_DIR
       export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
       python3 i8theta.py run s3 OUT --worker $SLURM_ARRAY_TASK_ID --of 64

   Create `logs/` first. The number 64 must be the same in `--array` and in `--of`.

4. If tasks are killed or time out, submit the same job again. Finished work units are skipped; an interrupted unit (at most 6 minutes of work) is redone.

5. When the queue is empty:

       python3 i8theta.py collect s3 OUT    # must say: 6720 of 6720 units present
       python3 readout.py OUT/s3_result.json

6. Copy back the folder `OUT/` (or only `OUT/s3_result.json`, 30 kB, with its checksum):

       sha256sum OUT/s3_result.json
       tar czf i8theta-OUT.tar.gz OUT logs

## What the readout prints

For each of the 32 hypotheses on the relative signs (16 for the five shapes, 2 for the two orientations of the charged pair): whether the 31 conditions hold, and if so the constant `c` and `b³ = −c` modulo the prime. A complete run ends in one of three ways: exactly one hypothesis passes; none passes; several pass (then the signs are not identified).

## Without a cluster

A workstation with 16 cores does it in about 11 hours: start 16 processes with `--worker 0 … 15 --of 16`, for example with `xargs -P 16` or `parallel`. A laptop with 8 cores needs about a day and can be stopped and restarted at any time.
