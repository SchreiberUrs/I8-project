#!/usr/bin/env python3
"""The third-order source of the twisted deformation on the released ten-leg tests.

Strategy agent B, I8 project, stage S0b, item 3.   python3 -I -B s0b_third_order_rows.py <D9 packet> <first row> <number of rows> [out.json]   (rows are evaluated in batches of I8_ROWS_PER_BATCH, default 16)

Master equation at order b^3:  delta c9 + (c5, c7) = 0.  The source (c5, c7) = B(c5, c7) + B(c7, c5)
on ten legs with nine forms and one vector is
    P_tw = B(c5[5 forms], c7[5 forms, 2 vectors]) + B(c7[7 forms], c5[3 forms, 2 vectors]).
The release's 262 tests have eight neutral forms C_i = h_i ^ a_i in the horizontal four-space and a
pair of charged legs, summed over eight pairs (S0/s0_brackets_vs_release.py, which reproduced the
release's cubic data with these states):
    q = 0..3, first kind :  vector (e_q, 0) at momentum (0, +1)   and   form with potential e_q at (-sum h, -1)
    q = 0..3, second kind:  form with potential e_q at (0, +1)    and   vector (e_q, (-sum h)_q) at (-sum h, -1)
The release stores its sewn lower source on the same tests: `physical_rows` of d9-mixed-result.json.
Test: P_tw summed over the eight pairs is proportional to physical_rows, row by row, with one constant.
The relative sign of the two kinds of pairs is a convention of the charged trace that I do not take
from the release; both signs are evaluated and reported.
"""
import json, os, pickle, struct, sys, time
from fractions import Fraction
here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [here, os.path.join(here, "..", "night")]
import numpy as np
from cochains import Cochain, P, sew, add

def load_frames(path):
    raw = open(path, "rb").read(); n = struct.unpack("<i", raw[:4])[0]; off = 4; out = []
    for _ in range(n):
        ha = np.frombuffer(raw, dtype="<i4", count=64, offset=off).reshape(8, 8).astype(np.int64); off += 256 + 336
        out.append((ha[:, :4], ha[:, 4:]))
    return out

def test_configs(h, a):
    """the eight ten-leg configurations (9 forms, 1 vector) of one test"""
    kF = np.zeros((8, 9, 5), dtype=np.int64); aF = np.zeros((8, 9, 5), dtype=np.int64)
    kV = np.zeros((8, 1, 5), dtype=np.int64); xV = np.zeros((8, 1, 5), dtype=np.int64)
    lm = -h.sum(axis=0)
    kF[:, :8, :4] = h; aF[:, :8, :4] = a
    for q in range(4):
        s = q                                   # first kind
        kV[s, 0, 4] = 1; xV[s, 0, q] = 1
        kF[s, 8, :4] = lm; kF[s, 8, 4] = -1; aF[s, 8, q] = 1
        s = 4 + q                               # second kind
        kF[s, 8, 4] = 1; aF[s, 8, q] = 1
        kV[s, 0, :4] = lm; kV[s, 0, 4] = -1; xV[s, 0, q] = 1; xV[s, 0, 4] = lm[q]
    assert not (kF.sum(axis=1) + kV.sum(axis=1)).any() and not (kV * xV).sum(axis=2).any()
    return kF % P, aF % P, kV % P, xV % P

def main():
    t0 = time.time(); d = sys.argv[1]; first = int(sys.argv[2]); count = int(sys.argv[3])
    frames = load_frames(os.path.join(d, "d9-ordinary-cubic-frames.bin")); assert len(frames) == 262
    rows = json.load(open(os.path.join(d, "d9-mixed-result.json")))["physical_rows"]
    c5 = Cochain.load(pickle.load(open(os.path.join(here, "c5.pkl"), "rb"))); c7 = Cochain.load(pickle.load(open(os.path.join(here, "c7.pkl"), "rb")))
    st1, st2 = [], []
    t1 = sew(c5.fun(5), (5, 0), c7.fun(5), (5, 2), cheap="f", stats=st1); t2 = sew(c7.fun(7), (7, 0), c5.fun(3), (3, 2), cheap="g", stats=st2)
    out = []; G = int(os.environ.get("I8_ROWS_PER_BATCH", "16")); todo = list(range(first, min(262, first + count)))
    for g0 in range(0, len(todo), G):
        grp = todo[g0:g0 + G]
        cfgs = [test_configs(*frames[r]) for r in grp]
        cfg = tuple(np.concatenate([c[i] for c in cfgs], axis=0) for i in range(4))
        V1 = t1(cfg).reshape(len(grp), 8); V2 = t2(cfg).reshape(len(grp), 8)
        for r, v1, v2 in zip(grp, V1, V2):
            v = (v1 + v2) % P
            fr = Fraction(rows[r]); rel = fr.numerator % P * pow(fr.denominator % P, P - 2, P) % P
            rec = {"row": r, "released": rel, "first_kind": int(v[:4].sum() % P), "second_kind": int(v[4:].sum() % P),
                   "term_c5c7": [int(v1[:4].sum() % P), int(v1[4:].sum() % P)], "term_c7c5": [int(v2[:4].sum() % P), int(v2[4:].sum() % P)]}
            out.append(rec)
            print("row %3d: released %10d   first kind %10d   second kind %10d   (%.0f s)" % (r, rel, rec["first_kind"], rec["second_kind"], time.time() - t0), flush=True)
        if len(sys.argv) > 4: json.dump(out, open(sys.argv[4], "w"))
    if len(sys.argv) > 4: json.dump(out, open(sys.argv[4], "w"))
    print("seven-leg evaluations done / possible: block with 5 forms %d / %d, block with 7 forms %d / %d"
          % (sum(b for a, b in st1), sum(a for a, b in st1), sum(b for a, b in st2), sum(a for a, b in st2)))
    for name, comb in (("sum of both kinds", lambda x: (x["first_kind"] + x["second_kind"]) % P), ("difference of the kinds", lambda x: (x["first_kind"] - x["second_kind"]) % P),
                       ("first kind alone", lambda x: x["first_kind"]), ("second kind alone", lambda x: x["second_kind"])):
        rat = set(); z = 0
        for x in out:
            m = comb(x)
            if x["released"] == 0 or m == 0: z += int(x["released"] == 0 and m == 0); rat.add("mismatch-zero") if (x["released"] == 0) != (m == 0) else None
            else: rat.add(m * pow(x["released"], P - 2, P) % P)
        print("%-24s: distinct ratios to the released rows %d of %d rows (both zero in %d)  %s" % (name, len(rat), len(out), z, sorted(rat, key=str)[:3] if len(rat) <= 3 else ""))
    print("seconds: %.0f" % (time.time() - t0))

if __name__ == "__main__":
    main()
