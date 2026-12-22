"""Compare the release's quintic (open_at, verbatim copy, exact rationals) with the auditor's unique
first-order cocycle, block by block, at random integer points."""
import sys, json, random, numpy as np
sys.path.insert(0, '/home/claude/audit'); sys.path.insert(0, '/home/claude/audit/release')
import e5, cochains as C
from fractions import Fraction
import release_quintic as RQ
P = e5.P
rng = np.random.default_rng(777)
b1 = C.Block(1,4,8,rng=rng, verbose=False); b3 = C.Block(3,2,9,rng=rng, verbose=False); b5 = C.Block(5,0,10,rng=rng, verbose=False)
mc = C.MultiCochain([b1,b3,b5])
D = C.d_matrix(mc, 6, [1,3,5], rng, 30)
K = C.nullspace(D); assert K.shape[0] == 1
kv = K[0]
R = random.Random(5)
def int_point(nF, nV):
    n = nF + nV
    while True:
        hs = [[R.randint(-3,3) for _ in range(5)] for _ in range(n-1)]
        hs.append([-sum(h[k] for h in hs) for k in range(5)])
        pol = []
        for i in range(n):
            v = [R.randint(-3,3) for _ in range(5)]
            if i >= nF:
                hh = hs[i]; hv = sum(a*b for a,b in zip(hh,v)); h2 = sum(a*a for a in hh)
                v = [h2*a - hv*b for a,b in zip(v,hh)]
            pol.append(v)
        return hs, pol
def mine(nF, nV, hs, pol):
    pts = {'types': e5.canon_types(nF,nV), 'h': np.array([hs],dtype=np.int64) % P, 'p': np.array([pol],dtype=np.int64) % P}
    vals = mc.eval(pts)[:,0]
    return int(sum(int(kv[i])*int(vals[i]) for i in range(len(kv))) % P)
def rel(nF, nV, hs, pol, out):
    n = nF + nV
    ids = tuple(i for i in range(n) if i != out)
    vec = set(range(nF, n))
    o = RQ.open_at(ids, [tuple(h) for h in hs], [tuple(p) for p in pol], vec, False)
    return sum(Fraction(a)*b for a,b in zip(o, pol[out]))
def modp(fr):
    fr = Fraction(fr); return fr.numerator % P * pow(fr.denominator % P, P-2, P) % P
res = {}
for (nF, nV) in [(1,4),(3,2),(5,0)]:
    for out in sorted(set([0, nF-1, nF, nF+nV-1]) & set(range(nF+nV))):
        ratios = []; zeros = 0
        for t in range(12):
            hs, pol = int_point(nF, nV)
            m = mine(nF, nV, hs, pol); r = modp(rel(nF, nV, hs, pol, out))
            if m == 0 and r == 0: zeros += 1; continue
            if m == 0: ratios.append('mine=0'); continue
            ratios.append(r * pow(m, P-2, P) % P)
        key = f'F{nF}V{nV} out-leg {out} ({"form" if out < nF else "vector"})'
        res[key] = {'distinct_ratios': len(set(ratios)), 'ratio_mod_p': list(set(ratios))[:3], 'both_zero': zeros}
        print(key, res[key], flush=True)
# normalise: ratio in block F1V4 with out = form leg
r0 = res['F1V4 out-leg 0 (form)']['ratio_mod_p'][0]
def lift(x):
    # small rational reconstruction
    for d in range(1, 200):
        nmr = x * d % P
        if nmr < 10**6: return f'{nmr}/{d}'
        if P - nmr < 10**6: return f'-{P-nmr}/{d}'
    return str(x)
for k, v in res.items():
    if v['distinct_ratios'] == 1:
        v['ratio_over_F1V4form'] = lift(v['ratio_mod_p'][0] * pow(r0, P-2, P) % P)
print(json.dumps(res, indent=1))
json.dump(res, open('/home/claude/audit/out/quintic_vs_release.json','w'), indent=1)
