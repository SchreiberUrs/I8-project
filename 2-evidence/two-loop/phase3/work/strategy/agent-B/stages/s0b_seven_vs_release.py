#!/usr/bin/env python3
"""My seven-leg tensor against the stored seven-leg tensor of the release.

Strategy agent B, I8 project, stage S0b, item 3.   python3 -I -B s0b_seven_vs_release.py <D9 packet> [sample | all]

The public packet D9-ordinary-ten-wave.zip stores the physical seven-leg tensor of the release in its
blocks with five and seven forms through its values on 176,080 "daughter frames":
    d9-seven-evaluation-map.json.gz   frames: [vector legs, form legs], each leg [momentum h, tester]
    d9-daughter-values-{5,7}.txt      frame index, integer value; d9-physical-coefficients-{5,7}.txt line 1: denominator
Here: my c7 (c7.pkl: the Ward solution on my positive spaces, scale fixed by the second-order
equation in the block with one form, c5 normalized to det * det) is evaluated on the same frames,
form legs as F = (h, tester), vector legs as V = (h, tester).
Test: the ratio  mine / stored  must be one constant on all frames of both blocks.
Nothing is fitted; the constant is the relative normalization of the two seven-leg tensors.
"""
import gzip, json, os, pickle, sys, time
here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [here, os.path.join(here, "..", "night")]
import numpy as np
from cochains import Cochain, P, inv_mod

def ratrec(r, bound=40000):
    """small n/d with n = r d modulo P, or None"""
    a, b, x0, x1 = P, r % P, 0, 1
    while b > bound: q = a // b; a, b, x0, x1 = b, a - q * b, x1, x0 - q * x1
    return (b if x1 > 0 else -b, abs(x1)) if x1 and abs(x1) <= bound else None

def main():
    t0 = time.time(); d = sys.argv[1]; mode = sys.argv[2] if len(sys.argv) > 2 else "sample"
    z = json.load(gzip.open(os.path.join(d, "d9-seven-evaluation-map.json.gz"), "rt")); frames = z["frames"]
    c7 = Cochain.load(pickle.load(open(os.path.join(here, "c7.pkl"), "rb")))
    rng = np.random.default_rng(1212); consts = {}
    for b in (7, 5):
        lines = open(os.path.join(d, "d9-physical-coefficients-%d.txt" % b)).read().split("\n")
        den = int(lines[0]) % P; assert den
        X = {}
        with open(os.path.join(d, "d9-daughter-values-%d.txt" % b)) as f:
            for line in f:
                i, y = line.split()[:2]; X[int(i)] = int(y)
        idx = sorted(X)
        assert all(len(frames[i][1]) == b and len(frames[i][0]) == 7 - b for i in idx)
        if mode == "sample": idx = sorted(int(i) for i in rng.choice(idx, size=min(len(idx), 3000 if b == 5 else 1500), replace=False))
        f = c7.fun(b); ratios = {}; zeros_both = zeros_mine = zeros_theirs = 0; chunk = 3000 if b == 5 else 1200
        for s in range(0, len(idx), chunk):
            part = idx[s:s + chunk]
            kF = np.array([[leg[0] for leg in frames[i][1]] for i in part], dtype=np.int64) % P
            aF = np.array([[leg[1] for leg in frames[i][1]] for i in part], dtype=np.int64) % P
            if b < 7:
                kV = np.array([[leg[0] for leg in frames[i][0]] for i in part], dtype=np.int64) % P
                xV = np.array([[leg[1] for leg in frames[i][0]] for i in part], dtype=np.int64) % P
                assert not ((kV * xV % P).sum(axis=2) % P).any(), "a vector tester is not transverse"
            else:
                kV = np.zeros((len(part), 0, 5), dtype=np.int64); xV = kV.copy()
            assert not ((kF.sum(axis=1) + kV.sum(axis=1)) % P).any(), "total momentum not zero"
            mine = f((kF, aF, kV, xV))
            theirs = np.array([X[i] % P for i in part], dtype=np.int64) * int(inv_mod(np.array([den]))[0]) % P
            for m, t in zip(mine, theirs):
                m = int(m); t = int(t)
                if m == 0 and t == 0: zeros_both += 1
                elif m == 0: zeros_mine += 1
                elif t == 0: zeros_theirs += 1
                else:
                    r = m * pow(t, P - 2, P) % P; ratios[r] = ratios.get(r, 0) + 1
            print("   %d forms: %d of %d frames   (%.0f s)" % (b, min(s + chunk, len(idx)), len(idx), time.time() - t0), flush=True)
        top = sorted(ratios.items(), key=lambda kv: -kv[1])[:4]
        print("block with %d forms: %d frames compared; both zero %d; only mine zero %d; only stored zero %d; distinct ratios %d"
              % (b, len(idx), zeros_both, zeros_mine, zeros_theirs, len(ratios)))
        print("   most frequent ratios mine/stored modulo P: %s" % [(r, n, ratrec(r)) for r, n in top], flush=True)
        consts[b] = top[0][0] if len(ratios) == 1 and not zeros_mine and not zeros_theirs else None
    ok = consts[5] is not None and consts[5] == consts[7]
    print("RESULT: one constant on each block: %s; the same constant on both blocks: %s; value %s"
          % (consts[5] is not None and consts[7] is not None, ok, ratrec(consts[5]) if ok else (consts, [ratrec(c) if c else None for c in consts.values()])))
    print("seconds: %.0f" % (time.time() - t0))

if __name__ == "__main__":
    main()
