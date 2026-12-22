"""Certify branch-species zeros for two neutral attachments over a whole strict pencil.
Use independent ordered paths, so no cancellation between diagrams is assumed.
All path numerators tested here are affine after common charged-frame rotation.
"""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations_with_replacement
from math import gcd, lcm
from time import process_time, perf_counter
import json
from joint_upper_currents import (COST, ULTRA, check_stop, read, hc, Q, RHO, pad,
                                 wedge, upper_pull, scale, stress, cs, H, C)

def primitive(values):
    den = lcm(*(v.denominator for v in values))
    vals = [int(v * den) for v in values]
    g = gcd(*vals) or 1
    return tuple(x // g for x in vals)

def integer_form(form):
    if not form:
        return {}
    return dict(zip(form, primitive(tuple(form.values()))))

def dual(i):
    return i + 5 if i < 5 else i - 5 if i < 10 else 10

@cache
def insert(mask, i):
    bit = 1 << i
    return 0 if mask & bit else (-1 if (mask & (bit - 1)).bit_count() % 2 else 1)

def clean(a):
    return {k: v for k, v in a.items() if v}

def dw(k, f):
    out = Counter()
    for i, x in enumerate(k):
        if x:
            for m, a in f.items():
                s = insert(m, i)
                if s:
                    out[m | (1 << i)] += s*x*a
    return clean(out)

def interior(k, f):
    out = Counter()
    for m, a in f.items():
        for i in bits(m):
            b = m ^ (1 << i)
            out[b] += insert(b, i)*k[dual(i)]*a
    return clean(out)

@cache
def bits(m):
    return tuple(i for i in range(11) if (m >> i) & 1)

def maxwell_density(h, n):
    # Twice the variation of sqrt(g) times the raised four-form. H is a
    # contravariant symmetric representation of the covariant metric wave.
    trace = sum(h.get((i, dual(i)), 0) for i in range(11))
    out = Counter({m: trace*x for m, x in n.items()})
    elements = defaultdict(list)
    for (i, j), value in h.items():
        elements[dual(j)].append((i, value))
    for m, x in n.items():
        for j in bits(m):
            rest = m ^ (1 << j)
            t = insert(rest, j)*x
            for i, value in elements[j]:
                s = insert(rest, i)
                if s:
                    out[rest | (1 << i)] -= 2*s*t*value
    return clean(out)

def trace_reverse(h):
    trace = sum(h.get((i, dual(i)), 0) for i in range(11))
    out = Counter({ij: 9*x for ij,x in h.items()})
    for i in range(11):
        out[i,dual(i)] -= trace
    return clean(out)

def main():
    start = perf_counter(); tic = process_time()
    centers = read(ULTRA/'rank-three-axis-centers.json')['centers']
    pairs = read(ULTRA/'rank-three-angular-rule.json')['hard_pairs']
    hard = {}
    for j, axes in enumerate(pairs):
        for axis, pair in enumerate(axes):
            for leg, raw in enumerate(pair):
                k = tuple(pad(hc.geom()[8+leg]))
                form = {int(m): Q(x) for m, x in raw.items()}
                f = integer_form(wedge(k, upper_pull(form, scale(-1,RHO[j]))))
                hard[j, axis, leg] = (k, f)
    tags, stats = {}, Counter()
    for ic, center in enumerate(centers):
        check_stop()
        hs, ns = [], []
        for row in center['centered_frequencies']:
            h = tuple(pad(tuple(map(Q, row))))
            for rep in ((-4,0,2,3), (Q(1,21),0,0,0)):
                hs.append(h)
                n = integer_form(wedge(h, hc.form(h[:5], rep+(0,))))
                assert all(m & (1<<9) for m in n)
                ns.append(n)
        for (j,axis,leg), (k, f) in hard.items():
            # Inverse g_eta sends h to h+eta(h) f4 and fixes the flux N.
            # The strict hard momentum and flux are constant in this chart.
            def momentum(indices, z):
                p = [sum(hs[i][a] for i in indices) for a in range(11)]
                p[9] += sum((RHO[j][a]+z*RHO[1-j][a])*p[a] for a in range(4))
                return primitive(tuple(x+y for x,y in zip(k,p)))
            h1 = [trace_reverse(stress(f,n)) for n in ns]
            c1 = [cs(f,n) for n in ns]
            q1 = [[momentum((i,), z) for z in (0,1)] for i in range(len(ns))]
            ff = [[dw(kp, form) for kp in two] for two,form in zip(q1,c1)]
            for i,l in combinations_with_replacement(range(len(ns)),2):
                species = 0
                for a,b in {(i,l),(l,i)}:
                    if any(stress(x,ns[b]) for x in ff[a]):
                        species |= H
                    density = maxwell_density(h1[a], ns[b])
                    if (any(cs(x,ns[b]) for x in ff[a])
                        or any(interior(momentum((a,b),z),density) for z in (0,1))):
                        species |= C
                first = int(bool(h1[i] or h1[l])) | 2*bool(c1[i] or c1[l])
                prev = (H | C if first & C else 0) | (C if first & H else 0)
                assert species & ~prev == 0
                tags[','.join(map(str,(ic,j,axis,leg,i,l)))] = species
                stats[str((leg,prev,species))] += 1
    result = dict(pair_tags=tags, counts=stats, cpu_s=process_time()-tic, elapsed_s=perf_counter()-start,
                  centers=len(centers), independent_path_test=True, slope_nodes=[0,1])
    (COST/'pair-upper-support.json').write_text(json.dumps(result,separators=(',',':'))+'\n',encoding='ascii')
    print('pair tags',len(tags),dict(stats),'CPU',result['cpu_s'],flush=True)

if __name__=='__main__':
    main()
