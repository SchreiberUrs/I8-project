"""C10 (track C): FastDefect.Jvec (per-field vectors) equals Defect.Jvec (direct) for all positions k = 0..6."""
import os as _os, sys, json
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from C0010_surplus import Surplus, FastDefect
from C0010_defect import Defect
from C0009_e1theta import A6
from C0004_bghost import P
import C0008_localized as L
st = Surplus(Aprime=A6[:5])
res = {}
for c in (A6[0], A6[3]):
    a = Defect(st, 7, st.theta_row(c)); b = FastDefect(st, 7, st.theta_row(c))
    for k in range(7):
        A1, B1 = a.Jvec(k); A2, B2 = b.Jvec(k)
        res['c%d_k%d' % (c, k)] = bool(np.all((A1 - A2) % P == 0) and np.all((B1 - B2) % P == 0))
print(res, all(res.values()))
json.dump(dict(prime=P, checks=res, all=all(res.values())), open('C0010-fastcheck%s.json' % L.H.SUF, 'w'), indent=1)
