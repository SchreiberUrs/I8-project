"""G3b audit: independent check of the A12 rank-five upper point and of the B9.3 eight-plane e.
Reads only the released D9 archive (hard centre). Exact rational arithmetic (fractions + sympy rank).
Usage: python3 -B g3b_point.py <path-to-D9-ordinary-ten-wave.zip> <out.json>
"""
import sys, json, zipfile, hashlib
from fractions import Fraction as Q
from itertools import combinations
import sympy as sp

zpath, outp = sys.argv[1], sys.argv[2]
sha = hashlib.sha256(open(zpath,'rb').read()).hexdigest()
g = json.loads(zipfile.ZipFile(zpath).read('d9-ordinary-cut-coverage.json'))['geometries'][0]
h = [tuple(Q(c) for c in row) for row in g['center']]
assert len(h) == 10 and all(len(r) == 5 for r in h)

# 11-dim complexified Minkowski in Witt coordinates (e1..e5 | f1..f5 | e0); e_i.f_j = delta_ij, e0.e0 = 1
def dot(x, y):
    return sum(x[i]*y[5+i] + x[5+i]*y[i] for i in range(5)) + x[10]*y[10]
def add(*vs): return tuple(sum(c) for c in zip(*vs))
def sc(a, v): return tuple(a*c for c in v)

R = (1, 2, 3, 5, 1)
v = (Q(-5,22), Q(3,11), Q(-5,22), Q(3,11), Q(0))
res = {}
res['v_dot_h8'] = str(sum(a*b for a,b in zip(v, h[8])))
res['v_dot_h9'] = str(sum(a*b for a,b in zip(v, h[9])))
res['v_dot_R'] = str(sum(a*b for a,b in zip(v, R)))
V = [(Q(0),)*5]*8 + [v, tuple(-c for c in v)]
P = [tuple(hh) + tuple(vv) + (Q(0),) for hh, vv in zip(h, V)]
res['null'] = all(dot(p,p) == 0 for p in P)
res['conserved'] = add(*P) == (0,)*11
# H9 = { x in Witt10 : n.x = 0 } with Witt normal n, plus e0-component zero (e0 is the 2nd normal)
n = (-1,-2,-3,-5,-1, 0,0,0,0,1, 0)
s = (-1,-2,-3,-5,1, 0,0,0,0,1, 0)
res['n_sq'] = dot(n,n); res['s_sq'] = dot(s,s); res['s_dot_n'] = dot(s,n)
res['all_in_H9'] = all(dot(n,p) == 0 and p[10] == 0 for p in P)
res['all_in_e8'] = all(dot(s,p) == 0 for p in P)
# A12 generators of H9: e1..e4, f^j - R_j f^5 (j=1..4), R + f^5
def e(i): return tuple(Q(int(k==i)) for k in range(11))
def f(i): return tuple(Q(int(k==5+i)) for k in range(11))
gens = [e(i) for i in range(4)] + [add(f(j), sc(-R[j], f(4))) for j in range(4)] + [add(tuple(Q(r) for r in R)+(0,)*6, f(4))]
res['gens_in_H9'] = all(dot(n,x) == 0 and x[10] == 0 for x in gens)
res['last_gen_sq'] = str(dot(gens[-1], gens[-1]))
G9 = sp.Matrix([[dot(a,b) for b in gens] for a in gens])
res['H9_gram_det'] = str(G9.det()); res['H9_gens_rank'] = sp.Matrix([list(x) for x in gens]).rank()
# e8 = H9 cap s^perp: basis by nullspace inside span(gens)
A = sp.Matrix([[dot(s, x) for x in gens]])
ns = A.nullspace()
e8 = [tuple(sum(c*gens[k][i] for k,c in enumerate(vec)) for i in range(11)) for vec in ns]
G8 = sp.Matrix([[dot(a,b) for b in e8] for a in e8])
res['e8_dim'] = len(e8); res['e8_gram_det_nonzero'] = G8.det() != 0
res['s_in_H9'] = dot(n,s) == 0
res['rank_momenta'] = sp.Matrix([list(p) for p in P]).rank()
res['gram_rank'] = sp.Matrix([[dot(a,b) for b in P] for a in P]).rank()
# proper one-charge channels: charged a in {8,9} plus k neutrals, 1<=k<=7
hist = {}; zero = 0; cnt = 0
for a in (8, 9):
    for k in range(1, 9):
        for S in combinations(range(8), k):
            q = add(P[a], *(P[i] for i in S)); m = dot(q, q)
            if k < 8:
                cnt += 1
                if m == 0: zero += 1
                hist[str(m)] = hist.get(str(m), 0) + 1
            else:
                res.setdefault('full_neutral_sum_mass', []).append(str(m))
res['proper_channels'] = cnt; res['proper_channels_zero_mass'] = zero
res['mass_histogram'] = dict(sorted(hist.items()))
res['input_zip_sha256'] = sha
json.dump(res, open(outp, 'w'), indent=1)
print(json.dumps({k: res[k] for k in res if k != 'mass_histogram'}, indent=1))
