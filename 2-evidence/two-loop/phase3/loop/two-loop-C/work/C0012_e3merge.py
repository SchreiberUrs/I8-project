"""Merge the two E3 runs (run A: s = 1..21 from its log, run B: s = 22..27 JSON) and fit; same as one default run."""
import json, re, sys
from C0004_bghost import P
from C0011_contour import ratfit
A = {}
for line in open(sys.argv[1]):
    m = re.match(r's (\d+) t0 (\d+) (\d+) ', line)
    if m: A[(int(m.group(1)), int(m.group(2)))] = int(m.group(3))
B = json.load(open(sys.argv[2]))
out = dict(prime=P, family='E3(1,2,3)', pinned=True, fits={})
for key in [k for k in B['fits'] if k.endswith('_values')]:
    t0 = int(key[1:-7])
    Bv = dict(zip(B['s_values'], B['fits'][key]))
    over = [s for s in Bv if (s, t0) in A]
    assert over and all(Bv[s] == A[(s, t0)] for s in over), 'runs disagree on the overlap'   # determinism check
    out['overlap_checked'] = over
    ss = sorted(set(s for (s, t) in A if t == t0) | set(Bv))
    vals = [A[(s, t0)] if (s, t0) in A else Bv[s] for s in ss]
    assert ss == list(range(1, len(ss) + 1)), ss
    out['s_values'] = ss
    out['fits']['t%d' % t0] = ratfit(ss, vals)
    out['fits']['t%d_values' % t0] = vals
print(json.dumps(out['fits'], indent=None)[:400])
json.dump(out, open('C0012-e3orders.json', 'w'), indent=1)
