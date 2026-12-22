"""Exact four-prime bound. Default mode never opens any modular collection."""
import ast
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import hashlib
import itertools
import json
from math import factorial, gcd, isqrt, lcm, prod
import os
from pathlib import Path
import sys
import time

import numpy as np

AREA = Path(__file__).resolve().parent
PACKAGE = AREA.parent / "strategy/agent-B/stages/package-v1.1"
PRIMES = (67108859, 67108837, 67108819, 67108777)
MODULUS = prod(PRIMES)
SHAPES = ((1,6,6), (2,5,6), (3,4,6), (3,5,5), (4,4,5))
SOURCES = {
    "i8theta.py": "595e77ebff6f67ea12efcec28467517e138ce7ca6feb5826eeced2302fa85293",
    "theta_kernel.c": "0d7785a126748c33f24c1af6b818177bbeaebb5e94cc2754bf86e39da4141e87",
    "released_tests.npy": "b0ecf148608f60e0f46c544d3cccb39b337e54c355e6c7f11f1074f5b330eefc",
}

def guard():
    if not __debug__:
        raise RuntimeError("assertions must be enabled")
    assert os.getpriority(os.PRIO_PROCESS, 0) == 19
    assert len(os.sched_getaffinity(0)) == 1
    assert not (AREA / "inbox/STOP").exists(), "controller STOP"

def frozen_geometry():
    for name, digest in SOURCES.items():
        assert hashlib.sha256((PACKAGE / name).read_bytes()).hexdigest() == digest
    tree = ast.parse((PACKAGE / "i8theta.py").read_text())
    funcs = {"hub_ends", "valid_patterns"}
    names = {"SHAPES", "IN_END", "OUT_END", "OPP", "V"}
    nodes = [n for n in tree.body if (isinstance(n, ast.FunctionDef) and n.name in funcs)
             or (isinstance(n, ast.Assign) and any(isinstance(t, ast.Name) and t.id in names for t in n.targets))]
    ns = {"itertools": itertools}
    exec(compile(ast.Module(body=nodes, type_ignores=[]), "frozen-patterns", "exec"), ns)
    assert ns["SHAPES"] == SHAPES
    return ns

@lru_cache(None)
def compositions(k, m):
    if m == 1:
        return ((k,),)
    return tuple((a, *tail) for a in range(k+1) for tail in compositions(k-a, m-1))

def det(rows):
    a = [list(row) for row in rows]
    sign = previous = 1
    for j in range(len(a)-1):
        i = next((i for i in range(j,len(a)) if a[i][j]), None)
        if i is None:
            return 0
        if i != j:
            a[i], a[j] = a[j], a[i]
            sign = -sign
        pivot = a[j][j]
        for i in range(j+1, len(a)):
            for k in range(j+1, len(a)):
                a[i][k], rem = divmod(a[i][k]*pivot - a[i][j]*a[j][k], previous)
                assert rem == 0
        previous = pivot
    return sign * a[-1][-1]

def placement_count(m, mom, weights):
    nonzero = Counter()
    for a in itertools.combinations(range(10), m[0]):
        rest = sorted(set(range(10))-set(a))
        for b in itertools.combinations(rest, m[1]):
            paths = (a, b, sorted(set(rest)-set(b)))
            jac = abs(det([[v*x for v in weights[i] for x in mom[l]] for i,path in enumerate(paths) for l in path]))
            if jac:
                nonzero[jac] += 1
    assert set(nonzero) == {243}
    size = 4 if len(set(m)) < 3 else 2
    canonical, rem = divmod(nonzero[243]*prod(map(factorial,m)),size)
    assert rem == 0
    return canonical

@lru_cache(None)
def spacing(m, k):
    if not m:
        return Fraction(k == 0)
    g = gcd(*(prod(map(factorial,alpha)) for alpha in compositions(k,m)))
    return Fraction(g, factorial(m+k))

@lru_cache(None)
def mixed(t, d):
    if not any(d):
        odd = lambda n: prod(range(1, 2*n+1, 2))
        return Fraction(prod(odd(b) for b in t), 4*odd(sum(t)+1))
    a = next(i for i in range(3) if d[i])
    t1, d1 = list(t), list(d)
    t1[a] += 1
    d1[a] -= 1
    return mixed(tuple(t1),tuple(d1))-mixed(t,tuple(d1))

@lru_cache(None)
def transports(origin):
    choices = [compositions(i,3) for i in origin]
    return {(tuple(map(sum,zip(*rows))), tuple(rows[i][i] for i in range(3)))
            for rows in itertools.product(*choices)}

def below(caps):
    return itertools.product(*(range(c+1) for c in caps))

@lru_cache(None)
def path_factor(m,k):
    return prod(spacing(n,j) for n,j in zip(m,k))

def denominators(m, caps):
    e = tuple(5-i for i in m)
    da = db = 1
    for origin in below(caps):
        for k, diagonal in transports(origin):
            n = tuple(ei+oi-di for ei,oi,di in zip(e,origin,diagonal))
            da = lcm(da,(243*mixed(n,diagonal)*path_factor(m,k)).denominator)
    for n in below(caps):
        if sum(n) > 6:
            continue
        moment = mixed(tuple(a+b for a,b in zip(e,n)),(0,0,0))
        for v in below(tuple(a-b for a,b in zip(caps,n))):
            for t in compositions(sum(n),3):
                k = tuple(a+b for a,b in zip(v,t))
                if max(k) <= 6:
                    db = lcm(db,(243*moment*path_factor(m,k)).denominator)
    return da, db

def caps_and_counts(patterns):
    caps, counts = set(), Counter()
    for h1,h2,kinds in patterns:
        cs = [sum(s != "B" for s in path) for path in kinds]
        assert sum(s=="J" for path in kinds for s in path) + sum(h[0]=="J" for h in (h1,h2)) == 5
        slot, = [(a,j) for a,path in enumerate(kinds) for j,s in enumerate(path) if s in ("Sp","Sm")]
        counts[slot] += 1
        for hub,leg in (h1,h2):
            if hub == "BF":
                cs[leg] += 1
            else:
                assert hub == "J"
                cs[1] += 1
                cs[2] += 1
        assert sum(cs) == 8
        caps.add(tuple(cs))
    return sorted(caps), max(counts.values())

def norm2(v):
    return sum(x*x for x in v)

def wedge2(h,a):
    return norm2(h)*norm2(a) - sum(x*y for x,y in zip(h,a))**2

def ceiling_sqrt(n):
    root = isqrt(n)
    return root + int(root*root != n)

def fixture():
    z = np.load(PACKAGE / "released_tests.npy",allow_pickle=False)
    assert z.shape == (262,8,8) and z.dtype.kind in "iu"
    assert np.all(z[:,:,:4] == z[0,:,:4])
    h = [list(map(int,row))+[0] for row in z[0,:,:4]]
    s = list(map(sum,zip(*h)))[:4]
    h += [[0,0,0,0,1],[-v for v in s]+[-1]]
    # Evaluate squared lengths of 2*T*q after the shear; all operations are integers.
    k4 = 0
    for mask in range(1024):
        q = [sum(row[i] for j,row in enumerate(h) if mask>>j & 1) for i in range(5)]
        k4 = max(k4,norm2([2*q[i]-s[i]*q[4] for i in range(4)] + [10*q[4]]))
    neutral2 = max(prod(wedge2(h[j],list(map(int,row[j,4:]))+[0]) for j in range(8)) for row in z)
    c20 = sum(ceiling_sqrt(neutral2 * (100+norm2(s)-v*v) * (100+v*v)) for v in s)
    return h, s, Fraction(k4,4), neutral2, Fraction(c20,20)

def certificate():
    guard()
    ns = frozen_geometry()
    mom,s,k2,neutral2,charge = fixture()
    common, weight = 1, Fraction(0)
    details = []
    for shape in SHAPES:
        guard()
        m = tuple(i-1 for i in shape)
        caps, maxpat = caps_and_counts(ns["valid_patterns"](shape))
        witnesses = []
        for cap in caps:
            da,db = denominators(m,cap)
            witnesses.append({"cap": cap, "A": da, "B": db, "gcd": gcd(da,db)})
        ds = lcm(*(j["gcd"] for j in witnesses))
        common = lcm(common,ds)
        n = placement_count(m,mom,ns["V"])
        mass = mixed(tuple(5-i for i in m),(0,0,0))/prod(map(factorial,m))
        weight += n*243*maxpat*mass
        details.append({"shape": shape, "canonical": n, "max_patterns": maxpat,
                        "mass": str(mass), "d": ds, "witnesses": witnesses})
    # The factor 16 is the original integral tensor-norm bound. The shear has determinant 5.
    absolute = 16*k2**4*charge*weight/Fraction(5**5)
    scaled = absolute*common
    b = scaled.numerator//scaled.denominator
    assert MODULUS == 20282360037730328997864673906829
    assert all(all(p%j for j in range(2,isqrt(p)+1)) and gcd(p,common)==1 for p in PRIMES)
    assert 2*b < MODULUS
    return {"sources": SOURCES, "shapes": details, "neutral_sum": s, "K_squared": str(k2),
            "max_neutral_squared_area_product": neutral2, "charged_norm_sum_bound": str(charge),
            "weighted_mass": str(weight), "raw_absolute_bound": str(absolute), "common_denominator": common,
            "integer_bound": b, "twice_bound": 2*b, "four_prime_product": MODULUS,
            "strict_gap": MODULUS-2*b}

def centered(rows, common, bound):
    """Unique simultaneous lift of a list of independent raw rows at the four registered primes."""
    assert set(rows)==set(PRIMES) and 2*bound < MODULUS
    length = len(rows[PRIMES[0]])
    a, modulus = [0]*length, 1
    for p in PRIMES:
        raw = rows[p]
        assert len(raw)==length and all(type(v) is int and 0<=v<p for v in raw)
        inverse = pow(modulus,-1,p)
        a = [x + modulus*((common*y-x)*inverse % p) for x,y in zip(a,raw)]
        modulus *= p
    a = [x if 2*x<=modulus else x-modulus for x in a]
    if max(map(abs,a))>bound:
        raise ValueError("centered integer exceeds the certified bound")
    return a

def controls(common,bound):
    def residues(nums):
        return {p:[x*pow(common,-1,p)%p for x in nums] for p in PRIMES}
    points = [-bound,-1,0,1,bound]
    assert centered(residues(points),common,bound)==points
    try:
        centered(residues([bound+1]),common,bound)
    except ValueError:
        return
    raise AssertionError("outside-bound control accepted")

def recover_docs(docs, receipt):
    """Future operator entry point. Inputs require verified collection manifests and unit coverage."""
    keys = {"".join(map(str,shape)) for shape in SHAPES}
    rows = {}
    for doc in docs:
        p = doc["prime"]
        assert type(p) is int and p in PRIMES and p not in rows
        assert doc["mode"]=="s3" and doc["complete"] is True and set(doc["per_shape"])==keys
        if p==PRIMES[0]:
            assert doc["package_version"]=="1.0" and doc.get("orientations",[1,2])==[1,2]
        else:
            assert doc["package_version"]=="1.1" and doc["orientations"]==[2]
        total = [0]*262
        for pair in doc["per_shape"].values():
            assert len(pair)==2 and all(len(o)==262 for o in pair)
            assert all(type(x) is int and 0<=x<p for o in pair for x in o)
            if p!=PRIMES[0]:
                assert not any(pair[0])
            total = [(x+y)%p for x,y in zip(total,pair[1])]
        rows[p]=total
    d,b=receipt["common_denominator"],receipt["integer_bound"]
    nums=centered(rows,d,b)
    return {"orientation":2, "denominator":d, "numerators":nums,
            "rational_rows":[str(Fraction(n,d)) for n in nums]}

def collection_control(receipt):
    d,b=receipt["common_denominator"],receipt["integer_bound"]
    nums=[(1 if i%2 else -1)*(i*i+3) for i in range(262)]
    nums[0],nums[-1]=-b,b
    docs=[]
    for p in PRIMES:
        shapes={}
        for j,shape in enumerate(SHAPES):
            values=[(i+j+1)%p for i in range(262)] if j<4 else [
                (v*pow(d,-1,p) - (4*i+10))%p for i,v in enumerate(nums)]
            shapes["".join(map(str,shape))]=[[17 if p==PRIMES[0] else 0]*262,values]
        doc={"prime":p, "mode":"s3", "package_version":"1.0" if p==PRIMES[0] else "1.1",
             "complete":True,"per_shape":shapes}
        if p!=PRIMES[0]:
            doc["orientations"]=[2]
        docs.append(doc)
    assert recover_docs(reversed(docs),receipt)["numerators"]==nums

if __name__ == "__main__":
    args=sys.argv[1:]
    if args and (len(args)!=5 or args[0]!="--recover"):
        raise SystemExit("usage: four_prime_bound.py [--recover p1.json p2.json p3.json p4.json]")
    result=certificate()
    controls(result["common_denominator"],result["integer_bound"])
    collection_control(result)
    if args:
        result=recover_docs((json.loads(Path(p).read_text()) for p in args[1:]),result)
    print(json.dumps(result,indent=2))
