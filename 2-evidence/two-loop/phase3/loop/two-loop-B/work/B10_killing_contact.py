"""Bose-symmetric gauge-invariant contact in the pair-curvature ideal on the rank-five backgrounds."""
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import lcm
from pathlib import Path
from time import perf_counter
from zipfile import ZipFile
import json
import numpy as np
from B10_contact_exact import W,PACK,SEP,D2,A,neutral,strength,as_dict,inner_forms,sg
from B10_protected_tensor import geom

def add(d,k,v):
    if v:d[k]=d.get(k,0)+v
def interior(q,f):
    d={}
    for w,c in f.items():
        for j,i in enumerate(w):add(d,w[:j]+w[j+1:],(-1)**j*q[(i+5)%10]*c)
    return {w:v for w,v in d.items() if v}
def wedge(f,g):
    d={}
    for a,v in f.items():
        for b,x in g.items():
            if set(a).isdisjoint(b):add(d,tuple(sorted(a+b)),v*x*sg(a+b))
    return {w:v for w,v in d.items() if v}
def matches(v):
    if not v:
        yield ()
        return
    for j,b in enumerate(v[1:],1):
        for rem in matches(v[1:j]+v[j+1:]):
            yield ((v[0],b),)+rem
def read(normal):
    H,fx,weights=geom()
    with ZipFile(PACK) as z:hard=json.loads(z.read('d9-ordinary-cut-coverage.json'))['geometries'][0]['center']
    ch=json.loads((A/'A0012-onepoint-contact.json').read_bytes())['charged']
    retained=[j for j,w in enumerate(weights) if w];ww=[Q(weights[j])*Q(r['trace_over_lift_volume']) for j in retained for r in ch]
    P=[tuple([22*b for b in h]+[(int(i==8)-int(i==9))*x for x in (-5,6,-5,6,0)]) for i,h in enumerate(hard)]
    n=(-1,-2,-3,-5,-1,0,0,0,0,1)
    s=list(n);s[4]=1
    n=tuple(normal[0]*v+normal[1]*z for v,z in zip(s,n))
    val=[np.array([fx[j][2][i] for j in retained],dtype=object) for i in range(8)]
    basis=[tuple(neutral(h,s) for s in range(4)) for h in hard[:8]];ds=[1,1]
    for i in (8,9):
        raw=[r['charged_C'] if r['orientation']+8==i else r['physical']['C'] for r in ch]
        ds[i-8]=lcm(*(Q(v).denominator for t in raw for k,v in t))
        basis.append(tuple(as_dict(t,ds[i-8]) for t in raw))
    F=[[strength(p,c) for c in f] for p,f in zip(P,basis)]
    N=[[interior(n,f) for f in fs] for fs in F]
    alpha=[[{w[:2]:v for w,v in c.items()} for c in cs] for cs in basis[:8]]
    return P,F,N,alpha,val,ww,22**20*ds[0]*ds[1]*16
def solve(X=1,Y=0,normal=(0,1)):
    P,F,N,alpha,val,ww,den=read(normal)
    def prodp(i,j):
        return sum(v*P[j][(a+5)%10] for a,v in enumerate(P[i]))
    nvec=len(val[0]);zer=lambda:np.zeros((nvec,8),dtype=object)
    omega={};C={};mixed={};anchor={}
    for i,j in combinations(range(8),2):
        d=[[wedge(a,b).get((5,6,7,8),0) for b in alpha[j]] for a in alpha[i]]
        positions=[(s,t) for s,row in enumerate(d) for t,x in enumerate(row) if x]
        tag=(i,j)
        omega[tag]=((val[i]@np.array(d,dtype=object))*val[j]).sum(axis=1)
        raw=[[wedge(a,b) for b in N[j]] for a in N[i]]
        if positions:
            s,t=positions[0];c=d[s][t]
            assert all(v%c==0 for v in raw[s][t].values())
            C[tag]={w:v//c for w,v in raw[s][t].items()}
        else:C[tag]={}
        for s in range(4):
            for t in range(4):
                assert raw[s][t]=={w:v*d[s][t] for w,v in C[tag].items() if d[s][t]}
    for i in range(8):
        for c in (8,9):
            mixed[i,c]=[[wedge(x,y) for y in N[c]] for x in N[i]]
            anchor[i,c]=val[i]@np.array([[inner_forms(x,y) for y in F[c]] for x in F[i]],dtype=object)
    total=zer();anchor_values=[];count=0
    for a in range(10):
        for b in range(10):
            mass=prodp(a,b)
            if a==b or not mass:continue
            if (a<8)==(b<8):
                assert not mass
            h=min(a,b);c=max(a,b);other=17-c
            q=tuple(X*x+Y*y for x,y in zip(P[a],P[b]))
            def take(i,j,B):
                return interior(q,interior(tuple(x-y for x,y in zip(P[i],P[j])),B))
            Z={ij:take(*ij,T) for ij,T in C.items() if h not in ij}
            def gram(u,v):return inner_forms(Z[u],Z[v])
            V=zer()
            for i in range(8):
                if i==h:continue
                # The pair with the remaining charged field is always ordered neutral then charged.
                mix=[[take(i,other,f) for f in line] for line in mixed[i,other]]
                ob={e:val[i]@np.array([[inner_forms(value,F0) for F0 in line] for line in mix],dtype=object)
                     for e,value in Z.items() if i not in e}
                for G in matches(tuple(k for k in range(8) if k not in (i,h))):
                    u,v,w=G
                    product=omega[u]*omega[v]*omega[w]
                    kin=gram(u,v)*ob[w]+gram(u,w)*ob[v]+gram(v,w)*ob[u]
                    V+=product[:,None]*kin
                    count+=1
            V*=mass*anchor[h,c]
            total+=V
            subtotal=sum(w*r for w,r in zip(ww,V.flat))/den
            if subtotal:anchor_values.append([a,b,str(subtotal)])
    vals=[Q(x,den) for x in total.flat]
    result=sum(w*r for w,r in zip(ww,vals))
    return dict(q_weights=[X,Y],normal_s_n=list(normal),raw_upper=str(result),residues={str(p):result.numerator*pow(result.denominator,-1,p)%p for p in [1009,1013,65537]},
         nonzero_products=sum(map(bool,vals)),nonzero_anchors=anchor_values,accounted_matchings=count,
         reduced_value_digests={str(p):sha256(('\n'.join(str(v.numerator*pow(v.denominator,-1,p)%p) for v in vals)+'\n').encode()).hexdigest() for p in (1009,1013,65537)},
         exact_values_sha256=sha256(('\n'.join(map(str,vals))+'\n').encode()).hexdigest())
def main():
    t=perf_counter();res=[solve(1,0)]
    dst=W/'B10-killing-contact.json';src=(Path(__file__),W/'B10-protected-tensor.json',PACK,SEP,D2,W/'B10_contact_exact.py',A/'A0012-onepoint-contact.json')
    dst.write_text(json.dumps(dict(results=res,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print([(r['q_weights'],r['residues'],r['nonzero_products']) for r in res],round(perf_counter()-t,2),sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()
