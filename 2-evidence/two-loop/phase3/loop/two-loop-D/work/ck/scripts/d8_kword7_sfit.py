"""Track D: combine d8_kword7-svals-*.json and fit the s-dependence (C0011 ratfit, 3 check points); order at s = 0.
python3 -B d8_kword7_sfit.py file1.json file2.json ..."""
import os as _os, sys, json
sys.path.insert(0, _os.getcwd())
from C0011_contour import ratfit
vals = {}
for f in sys.argv[1:]:
    d = json.load(open(f))
    vals.update({int(k): int(v) for k, v in d['vals'].items()})
ss = sorted(vals)
fit = ratfit(ss, [vals[s] for s in ss])
out = dict(npoints=len(ss), s_values=ss, fit=fit)
print(out)
json.dump(out, open(_os.environ.get('OUT', 'd8_kword7-s-K-e0-j13-pin1-off-28pt.json'), 'w'), indent=1, default=str)
