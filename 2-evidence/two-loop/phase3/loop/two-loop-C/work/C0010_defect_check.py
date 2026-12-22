"""C10.1(b) (track C): single-determinant form of the one-defect factorization = defect sum = Wick engine, on 6 new random chains (seed 29)."""
import sys; import os as _os; sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np, json
from C0010_defect import *
st = E1T(Aprime=A6[:5]); t = 5
df = Defect(st, t, st.theta_row(A6[0]))
Ucols = [(u[0] + t * u[1]) % P for u in st.Upar]; Kc = Kof(st.k_low[0])
rng = np.random.default_rng(29)
res=[]
for n in range(6):
    it = random_items(st, rng)
    e = engine_strace(df, it, Ucols, Kc); a = defect_strace(df, it, Ucols, Kc, (1,0,0,1)); b = strace33(df, it, Ucols, Kc)
    res.append((e,a,b)); print(e, a, b, e==a==b, flush=True)
json.dump(dict(prime=P, seed=29, checks=res, all_agree=all(x[0]==x[1]==x[2] for x in res)), open('C0010-defect-check%s.json' % L.H.SUF,'w'))
