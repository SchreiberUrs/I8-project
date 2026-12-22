#!/usr/bin/env python3
"""S3 on one computer: start one worker per thread (as far as memory allows), show progress, forecast the remaining time.

Strategy agent B, I8 project.  Linux or WSL; python3 with numpy; gcc.

    python3 run_all.py --benchmark [MINUTES]     run for MINUTES (default 12) on all workers, print a forecast for the full run, stop
    python3 run_all.py                           run until all 6720 work units are done; stop with Ctrl-C; start again to resume
    options:  --workers N   (default: one per thread, limited by free memory)     --out DIR   (default: OUT-<prime>, with -o1 or -o2 for one orientation)
              --orientations 1|2|12   (version 1.1; default 12: both orientations of the charged pair)

Version 1.1: the prime is read from PRIME.txt (or the environment variable I8_PRIME).

Work units finished during a benchmark are kept.  Workers take the next free unit themselves, so fast and slow cores are both used fully.
"""
import os, sys, time, glob, subprocess, collections
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
TOTAL_PLACEMENTS = 967680; TOTAL_UNITS = 6720
GB_PER_WORKER = 0.6          # measured 0.14 GB after five minutes; bounded by about 0.3 GB (cache of at most 240 tables of 0.5 MB); 0.6 GB is asked for
GB_RESERVE = 1.0             # left for the system

def free_gb():
    try:
        for line in open("/proc/meminfo"):
            if line.startswith("MemAvailable:"): return int(line.split()[1]) / 1048576.0
    except OSError: pass
    return None

def main():
    a = sys.argv[1:]; val = lambda k, d: a[a.index(k) + 1] if k in a and a.index(k) + 1 < len(a) and not a[a.index(k) + 1].startswith("--") else d
    prime = int(os.environ.get("I8_PRIME") or open(os.path.join(HERE, "PRIME.txt")).read().split()[0]); orient = val("--orientations", "12"); assert orient in ("1", "2", "12")
    bench = "--benchmark" in a; minutes = float(val("--benchmark", 12)); out = os.path.join(HERE, val("--out", "OUT-%d%s" % (prime, "" if orient == "12" else "-o" + orient))); os.makedirs(out, exist_ok=True)
    print("package version 1.1; prime %d; orientations %s; output directory %s" % (prime, orient, os.path.basename(out)))
    threads = os.cpu_count() or 1; mem = free_gb(); fit = threads if mem is None else max(1, int((mem - GB_RESERVE) / GB_PER_WORKER)); n = int(val("--workers", min(threads, fit)))
    print("threads: %d; free memory: %s; workers: %d (%.1f GB asked for per worker)" % (threads, "unknown" if mem is None else "%.1f GB" % mem, n, GB_PER_WORKER))
    if mem is not None and n > fit: print("WARNING: more workers than the free memory allows by my rule (%d)" % fit)
    subprocess.check_call([sys.executable, "-B", os.path.join(HERE, "i8theta.py"), "plan"], stdout=subprocess.DEVNULL)      # compiles the kernel once
    counted = {}                                                                                                               # result file -> placements
    def finished():
        for f in glob.glob(os.path.join(out, "s3_*.npz")):
            if f.endswith(".tmp.npz") or f in counted: continue
            try: counted[f] = int(np.load(f)["placements"])
            except Exception: pass
        return len(counted), sum(counted.values())
    rounds = 0
    while True:
        for f in glob.glob(os.path.join(out, "*.lock")) + glob.glob(os.path.join(out, "progress_*.txt")) + glob.glob(os.path.join(out, "*.tmp.npz")): os.remove(f)
        nu, npl = finished()
        if nu >= TOTAL_UNITS: break
        print("%s  work units done: %d of %d; placements done: %d of %d (%.1f%%)" % (time.strftime("%H:%M:%S"), nu, TOTAL_UNITS, npl, TOTAL_PLACEMENTS, 100.0 * npl / TOTAL_PLACEMENTS), flush=True)
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        procs = [subprocess.Popen([sys.executable, "-B", os.path.join(HERE, "i8theta.py"), "run", "s3", out, "--dynamic", "--orientations", orient], stdout=open(os.path.join(out, "worker_%02d.log" % i), "a"), stderr=subprocess.STDOUT, env=env) for i in range(n)]
        t0 = time.time(); hist = collections.deque(); base = npl; stop = False
        def live():
            tot = 0; rss = 0
            for f in glob.glob(os.path.join(out, "progress_*.txt")):
                try: x = open(f).read().split(); tot += int(x[0]); rss = max(rss, int(x[1]))
                except Exception: pass
            return tot, rss
        try:
            while any(p.poll() is None for p in procs):
                time.sleep(30); el = time.time() - t0; cur, rss = live(); hist.append((el, cur))
                while len(hist) > 1 and hist[0][0] < el - 360: hist.popleft()
                rate_all = cur / el if el > 0 else 0.0; rate_now = (cur - hist[0][1]) / (el - hist[0][0]) if len(hist) > 1 and el > hist[0][0] else rate_all
                nu, npl = finished(); left = TOTAL_PLACEMENTS - base - cur
                if int(el / 30) % 2 == 0 or bench:
                    print("%s  %5.1f min; placements per second: %.2f over the last %.0f min, %.2f since start; done %.1f%%; left %s; peak memory per worker %.2f GB" % (time.strftime("%H:%M:%S"), el / 60, rate_now, (el - hist[0][0]) / 60, rate_all,
                          100.0 * (base + cur) / TOTAL_PLACEMENTS, ("%.1f hours" % (left / rate_now / 3600)) if rate_now > 0 else "?", rss / 1048576.0), flush=True)
                if bench and el >= minutes * 60:
                    print("\nBENCHMARK, %d workers, %.0f minutes:" % (n, el / 60))
                    print("   placements per second: %.2f over the last %.0f minutes (use this one: it includes the slowing of a warm machine), %.2f over the whole time" % (rate_now, (el - hist[0][0]) / 60, rate_all))
                    if rate_now > 0: print("   FORECAST for the full S3 (967,680 placements): %.0f hours of wall time with this setting" % (TOTAL_PLACEMENTS / rate_now / 3600))
                    print("   peak memory per worker: %.2f GB" % (rss / 1048576.0)); stop = True; break
        except KeyboardInterrupt:
            print("\nstopping; finished work units are kept; start again to resume"); stop = True
        for p in procs:
            if p.poll() is None: p.terminate()
        for p in procs: p.wait()
        if stop: return
        rounds += 1
        if rounds > 5: print("workers end without finishing all units: look at the files OUT/worker_*.log"); return
    b = os.path.basename(out)
    print("ALL %d WORK UNITS ARE DONE.  Now:\n   python3 i8theta.py collect s3 %s\n   python3 readout.py %s/s3_result.json --json READOUT-%d.json\n   python3 reconstruct.py READOUT-67108859.json READOUT-%d.json --expect TARGET      (TARGET: the pre-registered value of c; first make READOUT-67108859.json from the version 1.0 result, see README.md)" % (TOTAL_UNITS, b, b, prime, prime))

if __name__ == "__main__":
    main()
