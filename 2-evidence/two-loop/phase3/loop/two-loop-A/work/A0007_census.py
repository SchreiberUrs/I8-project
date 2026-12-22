"""Unsigned species-flow census and exact attachment counts, independent of
Lorentz components, ghost signs, QAP cancellations and numerical timing.
Normal vertices have the source-free sharp-gauge CJS cubic species. A marked
vertex or an ordinary quartic with an external rigid ghost uses an explicit
charge/statistics envelope. The output distinguishes support from evaluated terms.
"""
from collections import Counter
from functools import cache
from itertools import product,permutations
from math import comb,factorial
import json
from A0006_benchmark import controls

SP=('h','A','p','c','C','w','W')
pair=(0,1,2,4,3,6,5)
gh=(0,0,0,1,-1,1,-1);odd=(0,0,1,1,1,0,0)
ordinary={'hhh','hAA','AAA','hpp','App','Cch','Cwp','Wcp','Wwh','WwA'}
ocs={tuple(sorted(SP.index(x) for x in s)) for s in ordinary}
rad=1<<56;axis=(1,rad,rad**8)
def allowed(word,marked):
    if not marked and len(word)==3:return tuple(sorted(word)) in ocs
    return sum(gh[i] for i in word)==int(marked) and sum(odd[i] for i in word)%2==int(marked)
@cache
def endpoints(w,marked):
    return [v for v in product(range(7),repeat=3) if allowed(v+((5,) if w else ()),marked)]
G=tuple(tuple(int(j==pair[i]) for j in range(7)) for i in range(7))
@cache
def transfer(kind,marked):
    # V with the following free propagator. Its second vertex index is dual.
    return tuple(tuple(sum((1 if kind=='solo' else axis[x])
                       for x in ((5,) if kind=='solo' else range(3))
                       if allowed((i,pair[j],x)+((5,) if kind=='contact' else ()),marked))
                 for j in range(7)) for i in range(7))
@cache
def path(spec):
    if not spec:return G
    L=path(spec[:-1]);R=transfer(*spec[-1])
    return tuple(tuple(sum(a*R[k][j] for k,a in enumerate(row) if a) for j in range(7)) for row in L)
def network(shape,ghost=None,mark=None):
    # Endpoints are -2,-1. Ordinary insertions carry (path,offset).
    # A separate zero-momentum ghost site has the id ('s',path,gap).
    ep=[endpoints(ghost==e,mark==e) for e in (-2,-1)]
    pieces=[]
    for p,l in enumerate(shape):
        v=[]
        for i in range(l+1):
            sx=('s',p,i)
            if ghost==sx:v.append(('solo',mark==sx))
            if i<l:v.append(('contact' if ghost==(p,i) else 'regular',mark==(p,i)))
        pieces.append(path(tuple(v)))
    X,Y,Z=pieces;total=0
    for a,b,c in ep[0]:
        x,y,z=X[a],Y[b],Z[c]
        total+=sum(x[i]*y[j]*z[k] for i,j,k in ep[1] if x[i] and y[j] and z[k])
    return total
def decode(total,n,parity):
    # The loose bound 3^n 7^(n+4) times at most 181 placements is below radix.
    assert 3**n*7**(n+4)*181<rad
    rows={}
    for f in range(n+1):
        for a in range(n+1-f):
            v=total//rad**(8*f+a)%rad
            if v:assert f%2==parity;rows[f'{n-a-f}h,{a}A,{f}psi']=v
    assert sum(v*rad**(8*int(k.split(',')[2][:-3])+int(k.split(',')[1][:-1])) for k,v in rows.items())==total
    return rows
def top(n,shape):
    sites=[-2,-1]+[(p,i) for p,l in enumerate(shape) for i in range(l)]
    gaps=[('s',p,i) for p,l in enumerate(shape) for i in range(l+1)]
    jobs={'ghost_and_mark_contact':[(g,g) for g in sites],
          'ghost_contact_other_mark':[(g,d) for g in sites for d in sites if g!=d],
          'ghost_standalone_at_mark':[(g,g) for g in gaps],
          'ghost_standalone_other_mark':[(g,d) for g in gaps for d in sites]}
    ordinary_result=decode(network(shape),n,0)
    marked={}
    for k,j in jobs.items():
        controls();z=[network(shape,g,d) for g,d in j]
        marked[k]=dict(placements=len(j),nonempty=sum(bool(v) for v in z),flows=decode(sum(z),n,1))
    return dict(shape=shape,ordinary=ordinary_result,marked=marked)
def routes(n):
    result={}
    for a in range(n,-1,-1):
        for b in range(min(a,n-a),-1,-1):
            c=n-a-b
            if c>b:continue
            s=(a,b,c);dup=Counter(i for i in s if i);g=2 if a>1 else 1
            for t in dup.values():g*=factorial(t)
            assert factorial(n)%g==0
            result[str(s)]=factorial(n)//g
    return result
def labelled(n,f):
    # Two independent endpoint sets and f ordered lists of nonempty blocks.
    r=[2**i for i in range(n+1)]
    for _ in range(f):
        for i in range(1,n+1):
            r[i]+=sum(comb(i,j)*r[i-j] for j in range(1,i+1))
    return r[n]
def attachments(n):
    # Burnside on the three path permutations and joint endpoint reversal.
    total=sum(c*(labelled(n,f)+f**n) for c,f in ((1,3),(3,1),(2,0)))
    assert total%12==0
    return total//12
def groups(q,parity):return sum(q-f+1 for f in range(parity,q+1,2))
def main():
    shapes=[(2,1,1),(2,2,1),(2,2,2),(3,2,2)];rows=[]
    for n,s in zip(range(4,8),shapes):
        controls();r=routes(n);g=[groups(n,i) for i in (0,1)]
        job=top(n,s)
        assert len(job['ordinary'])<=g[0]
        rows.append(dict(n=n,physical_composition_groups=g,routes=r,maximal_graphs=sum(r.values()),
              all_contact_graphs=attachments(n),balanced_skeleton=job))
    sources=[dict(q=q,K_h=groups(q,1),K_A=groups(q,1),K_psi=groups(q,0)) for q in range(7)]
    print(json.dumps(dict(rows=rows,ordinary_Kphi_xi=sources),indent=2))
if __name__=='__main__':main()
