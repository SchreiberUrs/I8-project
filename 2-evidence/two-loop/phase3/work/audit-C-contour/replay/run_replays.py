"""Run audit replays in this directory, serially, at p=1048573."""
from pathlib import Path
import hashlib
import json
import os
import subprocess
import sys
import time

here = Path(__file__).resolve().parent
prime = "1048573"
jobs = ("C0008_susyward", "C0009_parity", "C0009_cartan_legs", "C0011_jacobian", "C0011_sorders")
env = dict(os.environ, P20=prime, C6_PRIME=prime, SECTORS="m4", NSV="22",
           A6="0,1,2,3,4,5", OSEED="4711", ESEED="99", OUTSUF="-audit-m4",
           PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1", PYTHONUTF8="1",
           OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
           BLIS_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
env.pop("PYTHONPATH", None)
def stop_requested():
    return (here.parent / "STOP").exists()
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
for job in (sys.argv[1:] or jobs):
    if job not in jobs:
        raise SystemExit("Unknown replay " + job)
    if stop_requested():
        raise SystemExit("STOP")
    script = here / (job + ".py")
    log = here / (job + ".log")
    start = time.monotonic()
    print("Starting", job, flush=True)
    with log.open("w", encoding="utf-8") as stream:
        proc = subprocess.Popen([sys.executable, "-B", script.name, prime],
                                cwd=here, env=env, stdout=stream, stderr=subprocess.STDOUT)
        while proc.poll() is None:
            if stop_requested():
                proc.terminate()
                proc.wait()
                raise SystemExit("STOP")
            time.sleep(1)
    print(job, "return", proc.returncode, "seconds", round(time.monotonic() - start, 2),
          "log sha256", digest(log), flush=True)
    if proc.returncode:
        print(log.read_text(encoding="utf-8", errors="replace")[-2000:], flush=True)
        raise SystemExit(proc.returncode)

