"""Exact independent check of the four-prime height for frozen orientation two."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial, gcd, isqrt, lcm, prod
from pathlib import Path
import hashlib
import json
import os
import numpy as np
from verify_char0_bounds import minor_terms, jacobians

ROOT = Path(__file__).resolve().parent
PKG = ROOT.parent / 'strategy/agent-B/stages/package-v1.1'
SHAPES = ((1,6,6),(2,5,6),(3,4,6),(3,5,5),(4,4,5))
PRIMES = (67108859,67108837,67108819,67108777)

def patterns(m):
    # Gamma = upper = 1. Once the position of the unique vector site is fixed,
    # propagation of the preceding endpoint determines every interior vertex.
    hubs = [(1,1,1),(1,0,0),(0,1,0),(0,0,1)]
    for left,right in product(hubs,repeat=2):
        for vector in [(a,j) for a in range(3) for j in range(m[a])]:
            paths = []
            leg_count = 0
            for a,size in enumerate(m):
                prev = left[a]
                seq = []
                for j in range(size):
                    incoming = 1-prev
                    if vector == (a,j):
                        prev = 1-incoming
                        seq.append('sp' if incoming==0 else 'sm')
                    else:
                        prev = incoming
                        seq.append('eps' if incoming else 'wedge')
                        leg_count += (1-incoming)
                if prev == right[a]:
                    break
                paths.append(seq)
            else:
                if leg_count+1+int(sum(left)==1)+int(sum(right)==1)==7:
                    yield left,right,paths,vector

def slots(left,right,paths):
    # A union of index lines is a Kronecker identification. Its labels must be
    # one upper terminal (epsilon or v) and one covector, or it is a delta loop.
    sizes = list(map(len,paths))
    edges = [(a,j) for a in range(3) for j in range(sizes[a]+1)]
    binary_sites = sum(1 for h in (left,right) if sum(h)==1) + sum(t!='eps' for p in paths for t in p)
    traces = Counter()
    caps = [sum(t!='wedge' for t in p) for p in paths]
    for h in (left,right):
        if sum(h)==1:
            caps[h.index(1)] += 1
        else:
            caps[1] += 1
            caps[2] += 1
    for branch in product((0,1),repeat=binary_sites):
        choices = iter(branch)
        parent = {z:z for z in edges}
        labels = []
        direct_eps = []
        direct_pair = 0
        def find(z):
            while z!=parent[z]:
                z = parent[z]
            return z
        def link(z,w):
            parent[find(z)] = find(w)
        def term(z,label):
            labels.append((z,label))
        def epsilon(zs,internal):
            ident = len(direct_eps)
            direct_eps.append(internal)
            for z in zs:
                term(z,('eps',ident))
        for end,h in enumerate((left,right)):
            ee = [(a,sizes[a] if end else 0) for a in range(3)]
            if sum(h)==3:
                epsilon(ee,2)
            else:
                g = h.index(1)
                i,j = [a for a in range(3) if a!=g]
                if next(choices):
                    i,j = j,i
                link(ee[g],ee[j])
                term(ee[i],'cov')
        for a,path in enumerate(paths):
            for j,t in enumerate(path):
                i,k = (a,j),(a,j+1)
                if t=='eps':
                    epsilon((i,k),3)
                elif t=='wedge':
                    # Both orderings differ by sign and the names of the two covectors.
                    if next(choices):
                        i,k = k,i
                    term(i,'cov'); term(k,'cov')
                elif next(choices):
                    link(i,k)
                    direct_pair += 1
                else:
                    if t=='sm':
                        i,k = k,i
                    term(i,'cov'); term(k,'vec')
        assert len(direct_eps)==5 and sum(caps)==8
        by = {find(z):[] for z in edges}
        for z,e in labels:
            by[find(z)].append(e)
        loops = 0
        for ends in by.values():
            if not ends:
                loops += 1
                continue
            assert len(ends)==2 and ends.count('cov')==1
            other, = [e for e in ends if e!='cov']
            if other=='vec':
                direct_pair += 1
            else:
                kind,ident = other
                assert kind=='eps'
                direct_eps[ident] += 1
        assert direct_eps==[5]*5 and direct_pair==1
        traces[loops] += 1
    return tuple(caps),traces

@lru_cache(None)
def spacing_gcd(m,k):
    if not m:
        return int(k==0)
    return gcd(*(factorial(j)*spacing_gcd(m-1,k-j) for j in range(k+1)))

@lru_cache(None)
def simplex(m,k):
    return Q(spacing_gcd(m,k),factorial(m+k))

@lru_cache(None)
def angular(t):
    # E[x^t]/4, constructed by increasing one Dirichlet index at a time.
    if not any(t):
        return Q(1,4)
    a = next(i for i,x in enumerate(t) if x)
    u = list(t); u[a] -= 1
    return angular(tuple(u))*Q(2*u[a]+1,2*sum(u)+3)

@lru_cache(None)
def positive_mixed(t,h):
    # Absolute mixed integral: replace each 1-x_i by the other two x's.
    if not any(h):
        return angular(t)
    a = next(i for i,x in enumerate(h) if x)
    b,c = [i for i in range(3) if i!=a]
    n = h[a]
    d = list(h); d[a]=0
    val = 0
    for j in range(n+1):
        u = list(t); u[b]+=j; u[c]+=n-j
        val += comb(n,j)*positive_mixed(tuple(u),tuple(d))
    return val

def shifts(states,options,cut):
    out = set(states)
    for st in states:
        for changes in options:
            row = list(st)
            for pos in changes:
                row[pos]+=1
            if not cut or (sum(row[3:])<=6 and max(row[:3])<=6):
                out.add(tuple(row))
    return out

def denominators(m,cap):
    a_states = {(0,)*9} # destination powers, off-diagonal x, diagonal (1-x)
    b_states = {(0,)*6} # destination powers and powers contributed by x_i*S
    for i,count in enumerate(cap):
        for j in range(count):
            a_states = shifts(a_states,[(k,6+i if k==i else 3+i) for k in range(3)],False)
            b_states = shifts(b_states,[(i,)]+[(k,3+i) for k in range(3)],True)
    e = [5-i for i in m]
    def base(st):
        return 243*prod(simplex(i,j) for i,j in zip(m,st[:3]))
    da = lcm(*((base(st)*positive_mixed(tuple(e[i]+st[i+3] for i in range(3)),st[6:])).denominator for st in a_states))
    db = lcm(*((base(st)*angular(tuple(e[i]+st[i+3] for i in range(3)))).denominator for st in b_states))
    return da,db

def area2(h,a):
    return sum((h[i]*a[j]-h[j]*a[i])**2 for i,j in combinations(range(5),2))

def norms():
    z = np.load(PKG/'released_tests.npy',allow_pickle=False)
    assert z.dtype.kind in 'iu' and z.shape==(262,8,8) and (z[:,:,:4]==z[0,:,:4]).all()
    h = [list(map(int,v))+[0] for v in z[0,:,:4]]
    s = [sum(v[i] for v in h) for i in range(4)]
    h += [[0,0,0,0,1],[-v for v in s]+[-1]]
    h2 = [[2*k[i]-s[i]*k[4] for i in range(4)]+[10*k[4]] for k in h]
    q = [0]*5; mask = 0; bound = 0; witness = None
    masks = set()
    for n in range(1024):
        gray = n^(n>>1)
        masks.add(gray)
        if n:
            j = (mask^gray).bit_length()-1
            sign = 1 if gray&(1<<j) else -1
            q = [r+sign*v for r,v in zip(q,h2[j])]
        now = sum(v*v for v in q)
        if now>bound:
            bound,witness = now,gray
        mask = gray
    assert len(masks)==1024
    L = max(prod(area2(h[j],list(map(int,r[j,4:]))+[0]) for j in range(8)) for r in z)
    ceil = []
    for i in range(4):
        pot = [int(j==i) for j in range(5)]
        vector10 = [10*pot[j] for j in range(4)]+[-s[i]]
        rad = L*area2(h2[8],pot)*sum(v*v for v in vector10)
        u = isqrt(rad)
        ceil.append(u+(u*u!=rad))
    return h,s,Q(bound,4),witness,L,ceil,Q(sum(ceil),20)

def main():
    assert os.getpriority(os.PRIO_PROCESS,0)==19 and len(os.sched_getaffinity(0))==1
    h,s,k2,mask,L,ceil,C = norms()
    laplace = minor_terms(h)
    shapes = []
    W = 0; d = 1
    for shape in SHAPES:
        assert not (ROOT/'inbox/STOP').exists()
        m = tuple(i-1 for i in shape)
        caps = set(); counts = Counter(); traces = Counter()
        for left,right,paths,vector in patterns(m):
            cap,branches = slots(left,right,paths)
            caps.add(cap); counts[vector]+=1; traces.update(branches)
        vals = []
        for cap in sorted(caps):
            A,B = denominators(m,cap)
            vals.append(dict(cap=list(cap),A=A,B=B,gcd=gcd(A,B)))
        ds = lcm(*(t['gcd'] for t in vals))
        jac = jacobians(m,laplace)
        assert set(jac)=={0,243}
        n_ordered = jac[243]*prod(factorial(j) for j in m)
        orbit = 4 if len(set(m))<3 else 2
        assert n_ordered%orbit==0
        N = n_ordered//orbit
        mass = angular(tuple(5-x for x in m))/prod(factorial(j) for j in m)
        weight = 243*N*max(counts.values())*mass
        shapes.append(dict(shape=list(shape),canonical=N,max_patterns=max(counts.values()),mass=str(mass),d=ds,witnesses=vals,
                           branch_loops=dict(traces),pattern_count=sum(counts.values()),weight=str(weight)))
        d=lcm(d,ds); W+=weight
    H = Q(16,5**5)*k2**4*C*W
    B = (d*H).__floor__()
    M = prod(PRIMES)
    assert all(gcd(d,p)==1 and all(p%i for i in range(2,isqrt(p)+1)) for p in PRIMES)
    assert len(set(PRIMES))==4 and M>2*B
    return dict(shapes=shapes,K_squared=str(k2),subset_witness=mask,neutral_sum=s,max_neutral_squared_area_product=L,
                ceiling_roots=ceil,charged_norm_sum_bound=str(C),weighted_mass=str(W),raw_absolute_bound=str(H),
                common_denominator=d,integer_bound=B,twice_bound=2*B,four_prime_product=M,strict_gap=M-2*B)

if __name__=='__main__':
    print(json.dumps(main(),indent=2))
