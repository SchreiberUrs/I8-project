"""C9.2 (track C): validation of the E1Theta factorization against the Wick-Pfaffian engine (C0007_wick), with nonzero
values: random skeletons of 9 D-rows interleaved with the five fields, field j acted on by D_v (parity flipped), and a
regulator Theta-row after the fields, followed by the 23 U-rows.  Factorized: (-1)^inv det[9 pi | U] * int(fields..Theta),
inv = #(D-row before an odd item), the odd items being the odd fields and the Theta-row."""
import os as _os, sys, json, itertools
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from flint import nmod_mat
import C0007_wick as W
import C0008_localized as L
from C0008_validate_loc import Dop_item
from C0009_e1theta import E1T, A6
from C0009_e1 import VERT_CHAIN
from C0004_bghost import P

st = E1T(Aprime=A6[:5])
rng = np.random.default_rng(91)
t = 5
Ucols = [(u[0] + t * u[1]) % P for u in st.Upar]
Kc = L.Kof(st.k_low[0])
res = []
for trial in range(8):
    jx = int(rng.integers(0, 5))
    v = rng.integers(0, P, 32)
    cth = A6[int(rng.integers(0, 6))]
    th = st.theta_row(cth)
    dvecs = [rng.integers(0, P, 32) for _ in range(9)]
    nb = sorted(rng.integers(0, 6, 9).tolist())
    base = st.base_fields(t)
    idx = VERT_CHAIN.index(jx)
    fterms = list(base)
    fterms[idx] = st.dfield(base[idx], jx, v)
    items, pos = [], 0
    for fi in range(5):
        while pos < 9 and nb[pos] == fi:
            items.append(('D', pos)); pos += 1
        vj = VERT_CHAIN[fi]
        par = (0 if vj == st.lamv else 1) ^ (1 if vj == jx else 0)
        items.append(('F', par, fi))
    while pos < 9:
        items.append(('D', pos)); pos += 1
    items.append(('T',))
    oddpos = [i for i, it in enumerate(items) if (it[0] == 'F' and it[1] == 1) or it[0] == 'T']
    dpos = [i for i, it in enumerate(items) if it[0] == 'D']
    inv = sum(sum(1 for f in oddpos if f > d) for d in dpos) % 2
    det = int(nmod_mat([[int(x) for x in row] for row in np.stack(dvecs + Ucols, axis=1)], P).det())
    I = st.integrate(fterms + [[(1, [th], np.zeros((32, 32), dtype=np.int64))]])
    fac = (-1 if inv else 1) * det % P * I % P
    eng = 0
    for combo in itertools.product(*fterms):
        chain, ctot = [], 1
        for it in items:
            if it[0] == 'D':
                chain.append(Dop_item(dvecs[it[1]], Kc))
            elif it[0] == 'F':
                c, rows, M = combo[it[2]]
                ctot = ctot * c % P
                chain += [('G', M.tolist())] + [('L', [int(x) for x in r], [0] * 32) for r in rows]
            else:
                chain.append(('L', [int(x) for x in th], [0] * 32))
        if ctot:
            eng = (eng + ctot * W.stra(32, chain + [Dop_item(u, Kc) for u in Ucols])) % P
    res.append(dict(jx=jx, c=cth, factorized=fac, engine=eng, agree=(fac == eng)))
    print(res[-1], flush=True)
print('agree', sum(r['agree'] for r in res), 'of', len(res), 'nonzero', sum(1 for r in res if r['engine']))
json.dump(dict(prime=P, t=t, checks=res), open('C0009-e1t-validate%s.json' % L.H.SUF, 'w'), indent=1)
