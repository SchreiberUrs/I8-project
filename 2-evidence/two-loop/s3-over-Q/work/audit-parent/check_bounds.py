"""Check the finite constants used in REPORT-char0.md. No S3 kernel is built or run."""
import ast
import itertools
import json
import math
import os
import time
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

import numpy as np

area = Path(__file__).resolve().parent
work = area.parent
package = work / "strategy/agent-B/stages/package-v1.1"
assert not (area / "inbox/STOP").exists()
assert os.getpriority(os.PRIO_PROCESS, 0) == 19 and len(os.sched_getaffinity(0)) == 1

def compositions(total, size):
    if size == 1:
        yield (total,)
    else:
        for first in range(total + 1):
            for rest in compositions(total - first, size - 1):
                yield (first,) + rest

def determinant(rows):
    a = [list(r) for r in rows]
    last, sign = 1, 1
    for j in range(len(a) - 1):
        i = next((i for i in range(j, len(a)) if a[i][j]), None)
        if i is None:
            return 0
        if i != j:
            a[i], a[j] = a[j], a[i]
            sign = -sign
        pivot = a[j][j]
        for i in range(j + 1, len(a)):
            for k in range(j + 1, len(a)):
                v = a[i][k] * pivot - a[i][j] * a[j][k]
                a[i][k], rem = divmod(v, last)
                assert rem == 0
        last = pivot
    return sign * a[-1][-1]

def odd(t):
    return math.prod(range(1, 2*t + 1, 2))

@lru_cache(None)
def mixed(t, d):
    if not any(d):
        return F(math.prod(odd(i) for i in t), 4 * odd(sum(t) + 1))
    a = next(i for i in range(3) if d[i])
    u, v = list(t), list(d)
    u[a] += 1
    v[a] -= 1
    return mixed(tuple(u), tuple(v)) - mixed(t, tuple(v))

def normsq(v):
    return sum(x*x for x in v)

def area2(h, v):
    return normsq(h)*normsq(v) - sum(a*b for a,b in zip(h,v))**2

def ceilroot(n):
    t = math.isqrt(n)
    return t + int(t*t != n)

def check():
    start = time.process_time()
    z = np.load(package / "released_tests.npy").astype(int)
    assert z.shape == (262,8,8) and np.array_equal(z[:,:,:4], np.broadcast_to(z[0,:,:4], (262,8,4)))
    mom = [r.tolist()+[0] for r in z[0,:,:4]]
    mom.append([0,0,0,0,1])
    mom.append([-sum(v[i] for v in mom) for i in range(5)])
    k2 = max(normsq([sum(v[i] for j,v in enumerate(mom) if mask >> j & 1) for i in range(5)]) for mask in range(1024))
    neutral2 = max(math.prod(area2(mom[j], z[r,j,4:].tolist()+[0]) for j in range(8)) for r in range(262))
    charge = []
    for vector in (8,9):
        charge.append(0)
        for q in range(4):
            u = [int(i==q) for i in range(5)]
            v = u.copy()
            if vector == 9:
                v[4] = mom[9][q]
            charge[-1] += ceilroot(neutral2 * area2(mom[17-vector],u) * normsq(v))
    # Use the frozen pattern generator only, without importing i8theta (which builds a shared object).
    src = (package/"i8theta.py").read_text()
    tree = ast.parse(src)
    names = {'hub_ends','valid_patterns'}
    nodes = [v for v in tree.body if isinstance(v,ast.FunctionDef) and v.name in names or isinstance(v,ast.Assign) and any(isinstance(t,ast.Name) and t.id in {'SHAPES','IN_END','OUT_END','OPP','V'} for t in v.targets)]
    space = {'itertools':itertools}
    exec(compile(ast.Module(body=nodes,type_ignores=[]), 'frozen-patterns', 'exec'),space)
    denom = 1
    mag = F(0)
    for sh in space['SHAPES']:
        m = tuple(x-1 for x in sh)
        e = tuple(5-x for x in m)
        counts = Counter()
        for h1,h2,kinds in space['valid_patterns'](sh):
            counts.update((a,i) for a,seq in enumerate(kinds) for i,k in enumerate(seq) if k in ('Sp','Sm'))
        pat = max(counts.values())
        jacg = jmax = weight = count = 0
        multiplicity = F(math.prod(math.factorial(i) for i in m), 4 if len(set(sh)) < 3 else 2)
        for r in itertools.combinations(range(10),m[0]):
            left = sorted(set(range(10))-set(r))
            for s in itertools.combinations(left,m[1]):
                a = (r,s,sorted(set(left)-set(s)))
                mat = [[factor*x for factor in space['V'][path] for x in mom[j]] for path,L in enumerate(a) for j in L]
                j = abs(determinant(mat))
                jacg = math.gcd(jacg,j)
                jmax = max(jmax,j)
                weight += j
                count += int(j != 0)
        ds = 1
        for total in range(9):
            fac = math.lcm(*(math.prod(math.factorial(a+b) for a,b in zip(m,k)) for k in compositions(total,3)))
            xs = math.lcm(*(mixed(tuple(e[a]+nd[a] for a in range(3)),nd[3:]).denominator for nd in compositions(total,6)))
            ds = math.lcm(ds, F(jacg,fac*xs).denominator)
        denom = math.lcm(denom,ds)
        mass = mixed(e,(0,0,0)) / math.prod(math.factorial(v) for v in m)
        mag += multiplicity * weight * pat * mass
        print('shape',sh,'nonzero canonical',count*multiplicity,'jac_gcd/max',jacg,jmax,'sum_abs_jac',weight*multiplicity,'max_patterns',pat,'mass',mass,'den_X',ds)
        assert jmax < 2**25
    p = list(map(F,json.loads((work/'audit-twisted/replay/d9/d9-mixed-result.json').read_text())['physical_rows']))
    assert len(p)==262
    pp = 67108859
    dp = np.load(package/f'detector_{pp}.npz')['P']
    assert all(a.numerator*pow(a.denominator,-1,pp)%pp == int(b) for a,b in zip(p,dp))
    print('K2',k2,'neutral2',neutral2,'charge',charge,'weighted_mass',mag,'den_X',denom)
    print('P_den',math.lcm(*(x.denominator for x in p)),'Pmax',max(map(abs,p)))
    for name,unit,pol in [('X1',1,charge[0]),('X2',1,charge[1]),('A2',4,charge[1]),('A',8,sum(charge))]:
        d = unit*denom
        bound = math.floor(16*k2**4*mag*pol*denom)
        print(name,'den',d,'scaled_mag',bound,'bits(2B)',(2*bound).bit_length(),'n_for_p>2^25',math.ceil((2*bound).bit_length()/25))
    # Run the unchanged Python moment functions at p1, omitting the kernel-build section.
    os.environ['I8_PRIME']='67108859'
    ns={'__file__':str(package/'i8theta.py'),'__name__':'moment_spot'}
    exec(compile(src.split('# ------------------------------------------------------------------ compiled kernel')[0],'i8theta moments','exec'),ns)
    mu=ns['path_moments']((0,6))
    assert mu[ns['KCODE'][(1,1,0,0,0)]]==ns['fm'](F(5,24))
    sh=(2,5,6)
    tab=ns['x_table'](sh)
    nd=(0,1,0,1,0,0)
    val=mixed((4,2,0),(1,0,0))
    assert tab[sum(x*9**j for j,x in enumerate(nd))]==ns['fm'](val)
    print('moment spots at p1: path=5/24, mixed X=',val)
    print('cpu_seconds',round(time.process_time()-start,3))
if __name__=='__main__':
    check()
