"""Spin(9)-covariant nine-plane primitive data, modulo total derivatives, through ten slots.

All character arithmetic takes place over the integers. The odd cyclic order implements
constant-term integration by a proved exponent bound and is not a rank calculation.
"""
from functools import lru_cache
from itertools import combinations
from math import comb
from pathlib import Path
from time import process_time
import argparse
import json

from B14_primary_spin import (BITS, N, ONE, ZERO, PackedInt, adams, add, combine, fold,
                             interrupted, mul, pack, shift, symdegree, unpack, wedge)

ROOT = Path(__file__).resolve().parent
CAP, MAX_SLOTS = 40, 10


@lru_cache(None)
def orbits():
    remaining = set(combinations(range(1, (N+1)//2), 4))
    result = []
    for point in sorted(remaining.copy()):
        if point not in remaining:
            continue
        orbit = {tuple(sorted(min(k*x % N, -k*x % N) for x in point))
                 for k in range(1, (N+1)//2)}
        assert orbit <= remaining
        remaining -= orbit
        result.append((point, len(orbit)))
    assert not remaining and sum(m for _, m in result) == comb(26, 4)
    return result


def fields(point):
    tangent = [0] + [s*x for x in point for s in (1, -1)]
    vector = tangent + [0, 0]
    v = wedge(vector, 1)
    two = wedge(vector, 2)
    bosons = combine((1, mul(v, v)), (-1, two), (1, wedge(vector, 3)))
    spin = add(ONE, ONE)
    for x in point:
        half = x*pow(2, -1, N) % N
        spin = add(shift(spin, half), shift(spin, -half))
    fermions = mul(v, spin)
    ghosts = add(v, two)
    assert list(map(sum, (bosons, fermions, ghosts, spin))) == [231, 352, 66, 32]
    sym = symdegree(tangent, CAP//2)
    base = [mul(sym[w//2], fermions if w % 2 else bosons) for w in range(CAP+1)]
    return tangent, v, two, bosons, fermions, ghosts, spin, sym, base


def ordinary_powers(base):
    powers = [None] + [[(-1 if j % 2 and k % 2 == 0 else 1)*adams(base[j], k)
                        for j in range(CAP//k+1)] for k in range(1, MAX_SLOTS+1)]
    hs = [[1] + [0]*CAP]
    for n in range(1, MAX_SLOTS+1):
        row = [0]*(CAP+1)
        for k in range(1, n+1):
            prev = hs[n-k]
            for j, x in enumerate(powers[k]):
                z = k*j
                if k == n:
                    row[z] += x
                else:
                    for t in range(CAP-z+1):
                        row[z+t] += x*prev[t]
        row = [fold(v) for v in row]
        assert all(v % n == 0 for v in row)
        hs.append([v//n for v in row])
    return hs


@lru_cache(None)
def raw_powers():
    base = [(352 if j % 2 else 231)*comb(8+j//2, 8) for j in range(CAP+1)]
    hs = [[1] + [0]*CAP]
    for n in range(1, MAX_SLOTS+1):
        row = [sum((-1 if j % 2 and k % 2 == 0 else 1)*base[j]*hs[n-k][w-k*j]
                   for k in range(1, n+1) for j in range(w//k+1)) for w in range(CAP+1)]
        assert all(v % n == 0 for v in row)
        hs.append([v//n for v in row])
    return hs


def single(point, validate=False):
    tangent, v, two, B, F, G, S, sym, base = fields(point)
    weyl = ONE.copy()
    roots = list(point) + [a+s*b for i, a in enumerate(point) for b in point[:i] for s in (1,-1)]
    assert len(roots) == 16
    for alpha in roots:
        weyl = [2*x-y-z for x,y,z in zip(weyl, shift(weyl, alpha), shift(weyl,-alpha))]
    assert sum(weyl) == 0
    def weights(ch):
        return [sum(x*weyl[(-i-j) % N] for j,x in enumerate(ch)) for i in range(N)]
    def dot(row, ch):
        return sum(x*y for x,y in zip(row,ch))
    ctrl = [weyl[0], dot(weights(v),v), dot(weights(S),S), dot(weights(two),v)]
    exterior = [weights(wedge(tangent,j)) for j in range(10)]
    pairs = [weights(mul(A,g)) for A,g in ((B,G),(B,S),(F,G),(F,S))]
    ws = (38, 37, 39, 38)
    hs = ordinary_powers(base)
    psym = [PackedInt(pack(ch)) for ch in sym]
    result = []
    for m in range(2,MAX_SLOTS+1):
        if validate:
            assert all(sum(unpack(hs[m][w])) == raw_powers()[m][w] for w in range(CAP+1))
        c0 = sum((-1)**j * dot(row,unpack(hs[m][CAP-2*j])) for j,row in enumerate(exterior))
        marked = {w:unpack(fold(sum(psym[k]*hs[m-2][w-2*k] for k in range(w//2+1))))
                  for w in set(ws)}
        if validate:
            for w,ch in marked.items():
                assert sum(ch) == sum(comb(8+k,8)*raw_powers()[m-2][w-2*k] for k in range(w//2+1))
        c1 = [dot(row,marked[w]) for w,row in zip(ws,pairs)]
        result.append([c0,*c1])
    return ctrl, result


def certificate():
    begin = process_time()
    controls = [0]*4
    totals = [[0]*5 for _ in range(2,MAX_SLOTS+1)]
    for i,(point,mult) in enumerate(orbits()):
        if interrupted():
            raise RuntimeError('STOP or PAUSE')
        c,rows = single(point,validate=i % 64 == 0)
        controls = [a+mult*b for a,b in zip(controls,c)]
        totals = [[a+mult*b for a,b in zip(left,right)] for left,right in zip(totals,rows)]
    den = (N-1)*N**3
    assert controls == [den*x for x in (1,5,4,4)], controls
    assert all(v % den == 0 and v >= 0 for row in totals for v in row)
    keys = ('action','boson_antifield_ordinary_gauge','boson_antifield_SUSY',
            'fermion_antifield_ordinary_gauge','fermion_antifield_SUSY')
    rows = [dict(total_slots=m, **{k:x//den for k,x in zip(keys,row)})
            for m,row in enumerate(totals,2)]
    counts = {k:sum(row[k] for row in rows) for k in keys}
    return {'cyclic_order':N, 'B4_positive_roots':16, 'packing_bits':BITS,
            'Weyl_Galois_orbits':len(orbits()),'maximum_coordinate_bound':47,
            'invariant_controls':[x//den for x in controls], 'rows':rows, 'totals':counts,
            'all_primitive_coefficients':sum(counts.values()),
            'CPU_seconds':round(process_time()-begin,4)}


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--verify',action='store_true')
    parser.add_argument('--sample',action='store_true')
    args = parser.parse_args()
    if args.sample:
        t = process_time()
        c, z = single(orbits()[0][0],True)
        print(json.dumps({'orbits':len(orbits()),'CPU_seconds':process_time()-t,'sample':z[0]}))
    else:
        result = certificate()
        path = ROOT/'B14-second-circle.json'
        if args.verify:
            expected = json.loads(path.read_bytes())
            assert {k:v for k,v in result.items() if k != 'CPU_seconds'} == {
                k:v for k,v in expected.items() if k != 'CPU_seconds'}
            print('All nine-plane character orbits match.',result['CPU_seconds'],flush=True)
        else:
            tmp=path.with_suffix('.tmp')
            tmp.write_bytes((json.dumps(result,indent=2,sort_keys=True)+'\n').encode())
            tmp.replace(path)
            print(json.dumps(result),flush=True)
