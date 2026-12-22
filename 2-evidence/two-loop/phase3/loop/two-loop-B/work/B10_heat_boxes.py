"""Calibrate a local off-diagonal heat-parametrix recursion on the strict four-graviton pole."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import permutations, product
from math import factorial, prod
from pathlib import Path
from hashlib import sha256
from time import perf_counter
import json
from B10_angular_residue import half

W=Path(__file__).resolve().parent
A=W.parents[1]/'two-loop-A/work'
D=11
ZERO=(0,0,0,0)

def metric(s,t,u):
    return tuple(tuple(Q(v,2) for v in row) for row in
        ((0,s,u,t),(s,0,t,u),(u,t,0,s),(t,u,s,0)))

def inc(key,i,n):
    a=list(key)
    a[i]+=n
    return tuple(a)

def heat_chain(labels,g):
    """The (0,L) entry for a nilpotent matrix potential on one path.
    A connecting edge r->r+1 is exp(i p_labels[r] x). Coordinates are
    X_i=i p_i.(x-y). The upper triangular entry retains the specified order.
    For every suffix only 2*j+|alpha|<=8+2*len(suffix) can enter the log.
    """
    prev={0:{ZERO:Q(1)}}
    for m,label in enumerate(reversed(labels),1):
        cutoff=8+2*m
        cur={}
        for j in range(m,cutoff//2+1):
            lim=cutoff-2*j
            rhs=defaultdict(Q)
            for alpha,v in prev.get(j-1,{}).items():
                for n in range(lim-sum(alpha)+1):
                    rhs[inc(alpha,label,n)]-=v/factorial(n)
            for alpha,v in cur.get(j-1,{}).items():
                for r in range(4):
                    for s in range(r):
                        if alpha[r] and alpha[s] and g[r][s]:
                            beta=inc(inc(alpha,r,-1),s,-1)
                            if sum(beta)<=lim:
                                rhs[beta]-=2*g[r][s]*alpha[r]*alpha[s]*v
            cur[j]={q:v/(j+sum(q)) for q,v in rhs.items() if v}
        prev=cur
    return prev

def box_value(paths,g):
    @cache
    def wick(q):
        if not any(q):
            return Q(1)
        i=next(i for i,r in enumerate(q) if r)
        a=inc(q,i,-1)
        return sum(n*g[i][k]*wick(inc(a,k,-1)) for k,n in enumerate(a) if n and g[i][k])
    # Coefficient after stripping pi/epsilon; heat constants include gamma/sqrt(pi).
    def c(j):
        return Q(2)**(D-2-2*j)*half((D-1)//2-j-1)
    radial=1/(2**(D+1)*half((D-1)//2))
    def series(path):
        return [(2*j+sum(q),q,v*c(j)) for j,row in heat_chain(path,g).items() for q,v in row.items()]
    tables=[series(path) for path in paths]
    sums=defaultdict(Q)
    for triple in product(*tables):
        if sum(form[0] for form in triple)!=16:
            continue
        q=tuple(sum(form[1][i] for form in triple) for i in range(4))
        sums[q]+=prod(form[2] for form in triple)
    total=Q()
    for q,v in sums.items():
        deg=sum(q)
        assert deg%2==0
        total+=v*(-1)**(deg//2)*wick(q)/prod(D+2*j for j in range(deg//2))
    return radial*total

def main():
    tick=perf_counter()
    points=[]
    boxes=[]
    for t in range(7):
        channels=(1,t,-1-t)
        # Two sew topologies and the six channel labelings of the physical four-point cut.
        val=Q()
        for s1,t1,u1 in permutations(channels):
            g=metric(s1,t1,u1)
            p=box_value(((0,1),(2,3),()),g)
            n=box_value(((0,1),(2,),(3,)),g)
            boxes.append([s1,t1,u1,str(p),str(n)])
            val+=s1**2*(p+n)
        points.append(val)
    alpha=points[0]/2
    beta=(points[1]-66*alpha)/4
    assert all(points[t]==alpha*sum(x**6 for x in (1,t,-1-t))+beta*(t*(1+t))**2 for t in range(7))
    assert alpha==Q(438,48*5791500) and beta==Q(-53,48*5791500), (alpha,beta,points)
    independent=json.loads((A/'A0012-gaussian-boxes.json').read_bytes().decode('utf-8-sig'))
    assert points==list(map(Q,independent['pole_over_pi']))
    out=dict(method='off-diagonal matrix heat transport and exact S10 moments',normalized_coefficients=[str(alpha),str(beta)],
             slope_values=list(map(str,points)),box_values=boxes,inputs={p.name:sha256(p.read_bytes()).hexdigest()
             for p in (Path(__file__),W/'B10_angular_residue.py',A/'A0012-gaussian-boxes.json',A/'A0005-cut-to-pole.json')})
    dest=W/'B10-heat-boxes.json'
    dest.write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(alpha,beta,len(boxes),round(perf_counter()-tick,3),sha256(dest.read_bytes()).hexdigest())
if __name__=='__main__':
    main()
