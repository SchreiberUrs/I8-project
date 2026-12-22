"""Independent checks of the two Euler pages for the H6 audit. Reads archives in memory."""
from itertools import combinations
from math import comb, isqrt
from pathlib import Path
import json
import sys
import numpy as np

AUDIT = Path(__file__).resolve().parent
COLLAB = AUDIT.parent
CERT = COLLAB / "certificates" / "order3-H6"
ARCHIVE = COLLAB / "order2" / "replays" / "order3-separation-independent.zip"

def line_row(marked=False):
    # Work on a different split torus. Newton recurrences implement the super
    # symmetric ninth power on slots and ordinary/exterior powers elsewhere.
    slots, excess_max = (8,7) if marked else (9,6)
    n = 31
    tuples = np.array([a for a in combinations(range(n), 5) if sum(a) % n == 0], dtype=np.int64).T
    differences = [tuples[i]-tuples[j] for i in range(5) for j in range(5) if i != j]
    pairs = [-tuples[i]-tuples[j] for i,j in combinations(range(5),2)]
    bound = 32 * (24 if marked else 1)*10000**slots*comb(9+excess_max,excess_max)
    mod, results, primes = 1, [0]*(excess_max+1), []
    p = 31*3000 + 1
    while mod <= 2*bound:
        p += n
        if any(p%i == 0 for i in range(2,isqrt(p)+1)):
            continue
        omega = next(x for a in range(2,p) if (x:=pow(a,(p-1)//n,p)) != 1)
        roots = np.array([pow(omega,k,p) for k in range(n)],dtype=np.int64)
        def trace(exponents, r):
            return roots[(r*np.asarray(exponents))%n].sum(axis=0)%p
        def powers(exponents, limit, r=1, wedge=False):
            h = [np.ones(tuples.shape[1],dtype=np.int64)]
            adams = [None]+[trace(exponents,r*i) for i in range(1,limit+1)]
            for i in range(1,limit+1):
                total = sum(((-1 if wedge and a%2==0 else 1)*adams[a])*h[i-a] for a in range(1,i+1))
                h.append((total%p)*pow(i,-1,p)%p)
            return h
        jac = np.ones(tuples.shape[1],dtype=np.int64)
        for e in differences:
            jac = jac*(1-roots[e%n])%p
        jac = jac*pow(n**4,-1,p)%p
        assert int(jac.sum())%p == 1
        ghosts, kos = powers(pairs,excess_max),powers(tuples,excess_max//2,wedge=True)
        if marked:
            jac=jac*((trace(tuples,1)*trace(tuples,-1)-1)%p)%p
        cycle = {}
        for r in range(1,slots+1):
            h = powers(tuples,7,r)
            for excess in range(1+excess_max//r):
                e = 3+excess
                m = e//2
                char = h[m+1]*h[1]-h[m+2] if e%2 else (1 if r%2 else -1)*(h[m]*trace(-tuples,r)-h[m-1])
                cycle[r,r*excess] = char%p
        coeff = np.zeros((slots+1,excess_max+1,tuples.shape[1]),dtype=np.int64)
        coeff[0,0] = 1
        for q in range(1,slots+1):
            for e in range(excess_max+1):
                terms = (a*coeff[q-r,e-k] for (r,k),a in cycle.items() if r<=q and k<=e)
                coeff[q,e] = (sum(terms)%p)*pow(q,-1,p)%p
        for j in range(excess_max+1):
            v=sum((1 if k%2==0 else -1)*kos[k]*coeff[slots,excess_max-j-2*k] for k in range(1+(excess_max-j)//2))%p
            v=int(((jac*ghosts[j]%p)*v%p).sum())%p
            results[j] += mod*((v-results[j])*pow(mod,-1,p)%p)
        primes.append(p)
        mod *= p
    assert all(0<=v<=bound for v in results)
    return results, primes, tuples.shape[1]

def other_page():
    # Independent archived weight-polynomial implementation and determinant
    # evaluation of the shear differential. Use fresh exterior-evaluation points.
    sys.path.insert(0,str(ARCHIVE))
    import geometry_char as g
    from shear_boundaries import certify
    rows, sectors, edges = {}, [], []
    for ell in range(-16,1):
        for j in range(2,10):
            t2,k2=13+ell+5*j,3*(3-ell-j)
            if t2%2 or k2%2 or t2<6*j or not 0<=k2<=2*(15-j):
                continue
            t,k,s=t2//2,k2//2,9-j
            hard=g.hard(j,t)
            for p in range(7):
                mult=g.soft(p,s-k+p,k)
                pieces=[(w,n,mult[w]) for w,n in hard.items() if mult.get(w,0)]
                if not pieces: continue
                dim=sum(a*b for _,a,b in pieces)
                rows[ell+p]=rows.get(ell+p,0)+dim
                if ell+p==0:
                    if p:
                        sectors.extend((k,p,s-k+p,w,h) for w,h,_ in pieces)
                    else:
                        edges.append((j,t,k,dim))
    ranks=certify(sectors,17110826)['sectors']
    out=sum(r['outgoing']*r['hard_multiplicity'] for r in ranks)
    av=sum((1 if i%2==0 else -1)*v for i,v in rows.items() if i<0)
    return rows,edges,[(r['k'],r['p'],r['w'],r['middle'],r['incoming'],r['outgoing'],r['hard_multiplicity']) for r in ranks],av,out

if __name__ == '__main__':
    line, primes, classes = line_row()
    geo,edge,ranks,neg,out = other_page()
    line_sum=sum((1 if i%2==0 else -1)*v for i,v in enumerate(line))
    ceiling=line_sum+neg+geo[0]-out
    print(json.dumps(dict(line=line,primes=primes,classes=classes,geometric_totals=geo,edge=edge,shear=ranks,negative=neg,outgoing=out,bound=ceiling)))
