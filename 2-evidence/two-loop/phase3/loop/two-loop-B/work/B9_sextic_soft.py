"""Common closed six-field scalar densities on all three physical one-scalar soft faces."""
import hashlib
import json
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations
from pathlib import Path
from fractions import Fraction as Q
import B9_quintic_gram as q
from flint import fmpq_mat

P5 = q.pairs
P6 = list(combinations(range(6), 2))
PER6 = list(permutations(range(6)))
MASKS = {'s':(51, 102), '-':(15,), '+':(240,)}
def samples():
    out = []
    for seed in range(2340, 2500):
        try:
            a, b = q.kin(seed)
        except AssertionError:
            continue
        out.append((seed, a, b, [x*y for x, y in zip(a,b)]))
        if len(out) == 8:
            return out

def poly(spec, mask):
    q.TEST = {mask:Q(1)}
    q.contractions.cache_clear()
    return q.build(spec, [])[0]

def orbit_data(spec):
    slots = []
    for pp in PER6:
        pos = [pp.index(i) for i in range(6)]
        edges = []
        for i,j in P6:
            h = tuple(sorted((pos[i],pos[j])))
            edges.append(-1 if 5 in h else P5.index(h))
        slots.append((spec[pp[5]], tuple(spec[i] for i in pp[:5]), edges))
    return slots

def funcs(spec, geoms):
    tabs = []
    for t, masks in MASKS.items():
        if t not in spec:
            continue
        w = list(spec)
        w.remove(t)
        for m in masks:
            pc = poly(tuple(w), m)
            for k,(_,a,b,_) in enumerate(geoms):
                dic = {w:sum(c*q.product_list(a,i)*q.product_list(b,j) for (i,j),c in f.items())
                    for w,f in pc.items()}
                tabs.append((k,t,m,dic))
    return tabs

def main():
    gs = samples()
    rows = [(k,m) for k in range(len(gs)) for m in (51,102,15,240)]
    row_index = {v:i for i,v in enumerate(rows)}
    directions = []
    chosen = []
    coords = ['++--ss','+++---','+-ssss','ssssss']
    for spec in coords:
        tab = funcs(spec, gs)
        word = orbit_data(spec)
        orbit_seen = set()
        for i,j in combinations_with_replacement(range(len(P6)),2):
            orb = Counter((t,w,min(e[i],e[j]),max(e[i],e[j])) for t,w,e in word if min(e[i],e[j]) >= 0)
            flip = {'+':'-', '-':'+', 's':'s'}
            orb.update({(flip[t],tuple(flip[x] for x in w),ia,ib):v for (t,w,ia,ib),v in list(orb.items())})
            key = tuple(sorted(orb.items()))
            if key in orbit_seen:
                continue
            orbit_seen.add(key)
            orb_t = {s:[] for s in MASKS}
            for (t,w,aa,bb),v in orb.items():
                orb_t[t].append((w,aa,bb,v))
            col = [Q(0)]*len(rows)
            for k,t,m,pp in tab:
                ms = gs[k][3]
                col[row_index[k,m]] = sum(v*pp[w]*ms[e]*ms[f] for w,e,f,v in orb_t[t])
            if fmpq_mat([[str(v) for v in c] for c in chosen+[col]]).rank() > len(chosen):
                chosen.append(col)
                directions.append([spec,[P6[i],P6[j]]])
        print('completed',spec,len(chosen),flush=True)
        if len(chosen) == 11:
            break
    M = fmpq_mat([[str(v) for v in c] for c in chosen])
    keep = []
    for j in range(M.ncols()):
        ix = keep+[j]
        if fmpq_mat([[M[i,k] for k in ix] for i in range(M.nrows())]).rank() > len(keep):
            keep = ix
    A = fmpq_mat([[M[i,k] for k in keep] for i in range(M.nrows())])
    all_equal = all(c[row_index[k,15]] == c[row_index[k,240]] for c in chosen for k in range(len(gs)))
    V = json.loads((q.W/'B9-quintic-all.json').read_bytes())['extreme']
    assert V[0] == 'vv+-s' and list(V[1]) == [0,2]
    out = q.W/'B9-sextic-soft.json'
    out.write_text(json.dumps(dict(scalar_rank=M.rank(),recipes=directions,normal_reflection_sum=True,
        equal_charged_in_these_conventions=all_equal, probes=[(gs[rows[k][0]][0], rows[k][1]) for k in keep],
        matrix=[[str(A[i,j]) for j in range(A.ncols())] for i in range(A.nrows())],det=str(A.det()),
        vector_recipe=['vv+-ss',V[1]], vector_neutral_soft_extreme=2*V[2][0],inputs={
            p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),
            q.W/'B9_quintic_gram.py',q.W/'B9-quintic-all.json',q.W/'B9-quintic-charged.json')}),
        separators=(',',':'))+'\n',encoding='utf-8')
    print('scalar',A.nrows(),'minor mod1009',int(A.det())%1009,'equal',all_equal,'vector',2*V[2][0],
          hashlib.sha256(out.read_bytes()).hexdigest(),flush=True)
if __name__ == '__main__':
    main()
