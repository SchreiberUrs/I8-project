"""Read genuine scalar ten-form plane contacts on the complete fixed A12 upper."""
from functools import cache
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from itertools import product
from math import prod
from time import perf_counter
import hashlib
import json
from B9_weighted_contact import files,form,PACK,SEP,D2,W
import numpy as np

A=W.parents[1]/'two-loop-A/work'
P=1009
def md(v):
    f=Q(v)
    return f.numerator%P*pow(f.denominator,-1,P)%P
def dual(i):
    return (i+5)%10 if i<10 else 10
def norm(x):
    return {i:v%P for i,v in x.items() if v%P}
def wedge(v,f):
    out={}
    for j,x in enumerate(v):
        if not x:continue
        for m,y in f.items():
            if m&(1<<j):continue
            z=m|(1<<j)
            out[z]=out.get(z,0)+x*y*(-1)**((m% (1<<j)).bit_count())
    return norm(out)
def interior(v,f):
    out={}
    for j in range(11):
        x=v[dual(j)]
        if not x:continue
        for m,y in f.items():
            if not m&(1<<j):continue
            z=m^(1<<j)
            out[z]=out.get(z,0)+x*y*(-1)**((m% (1<<j)).bit_count())
    return norm(out)
def dot(x,y):
    return sum(t*y[dual(i)] for i,t in enumerate(x))%P
@cache
def signs(degree):
    seq=list(combinations(range(11),degree))
    masks=[sum(1<<i for i in w) for w in seq]
    reflected=[[dual(x) for x in w] for w in seq]
    return masks,[masks.index(sum(1<<i for i in w)) for w in reflected],np.array([
            (-1)**sum(k>j for z,k in enumerate(w) for j in w[z+1:]) for w in reflected],dtype=np.int64)
def dense(x,degree):
    return np.array([[v.get(m,0) for m in signs(degree)[0]] for v in x],dtype=np.int64)
def pair(w1,w2,degree):
    _,ix,sg=signs(degree)
    return (w1@(w2[:,ix]*sg).T)%P
def data():
    geometry,fixtures,weights=files();hard=geometry['center']
    v=list(map(md,('-5/22','3/11','-5/22','3/11','0')))
    mom=[tuple(x+[0]*6) for x in hard[:8]]+[tuple(hard[8]+v+[0]),tuple(hard[9]+[-k for k in v]+[0])]
    n=tuple([-1,-2,-3,-5,-1,0,0,0,0,1,0]);e=(0,)*10+(1,)
    assert dot(n,n)==P-2 and all(dot(n,q)==dot(q,q)==0 for q in mom)
    src=A/'A0012-onepoint-contact.json'
    charged=json.loads(src.read_bytes())['charged']
    coords=[j for j,t in enumerate(weights) if t]
    wt=np.array([md(Q(str(r['trace_over_lift_volume']))*weights[j]) for j in coords for r in charged],dtype=np.int64)
    waves=[];pol=[]
    for i in range(10):
        if i<8:
            potentials=[form(hard[i],tuple(int(a==b) for b in range(5))) for a in range(4)]
            pol.append(np.asarray([fixtures[j][2][i] for j in coords for r in charged],dtype=np.int64)%P)
        else:
            potentials=[{int(k):md(v) for k,v in (r['charged_C'] if r['orientation']+8==i else r['physical']['C'])} for r in charged]
            pol.append(np.tile(np.eye(8,dtype=np.int64),(len(coords),1)))
        waves.append([wedge(mom[i],c) for c in potentials])
    return mom,n,e,wt,waves,pol

def compute(scales):
    mom,n,e,wt,waves,pol=data()
    flat=[dense(x,4) for x in waves]
    three=[[[interior(v,f) for f in fs] for fs in waves] for v in (n,e)]
    def observe(i,j,g):
        return ((pol[i]@g%P)*pol[j]).sum(axis=1)%P
    W4={(i,j):observe(i,j,pair(flat[i],flat[j],4)) for i,j in combinations(range(10),2)}
    kn=[list(map(lambda fs:dense(fs,3),side)) for side in three]
    fac=pow(P-2,-1,P)
    W3={(i,j):observe(i,j,(fac*pair(kn[0][i],kn[0][j],3)+pair(kn[1][i],kn[1][j],3))%P)
        for i,j in W4}
    result={}
    for x,y in scales:
        acc=np.zeros(4,dtype=np.int64)
        active=0
        for a,b in product(range(10),repeat=2):
            if a==b:continue
            ab=tuple(sorted((a,b)));m=dot(mom[a],mom[b])
            if not W4[ab].any() and not W3[ab].any():continue
            q=tuple((x*c+y*d)%P for c,d in zip(mom[a],mom[b]))
            labels=tuple(i for i in range(10) if i not in (a,b))
            k=[[dense([interior(q,F) for F in side[i]],2) for i in range(10)] for side in three]
            edges={(i,j):observe(i,j,(fac*pair(k[0][i],k[0][j],2)+pair(k[1][i],k[1][j],2))%P)
                   for i,j in combinations(labels,2)}
            @cache
            def match(t):
                if not t:return 1,0
                v=0;z=0
                for idx,j in enumerate(t[1:],1):
                    u,w=match(t[1:idx]+t[idx+1:]);edge=edges[t[0],j]
                    v=(v+edge*u)%P
                    z=(z+edge*((w+dot(mom[t[0]],mom[j])*u)%P))%P
                return v,z
            H,J=match(labels)
            for c,M in enumerate((W4[ab],W3[ab])):
                p=(wt*M)%P
                acc[2*c]=(acc[2*c]+m*(p@H))%P
                acc[2*c+1]=(acc[2*c+1]+(p@J))%P
            active+=1
        result[str([x,y])]=[int(v) for v in acc]
        print(x,y,result[str([x,y])],active,flush=True)
    return result

def main():
    t=perf_counter()
    rows=compute([(1,0),(0,1),(1,1),(1,-1),(1,2),(2,3)])
    dest=W/'B10-adapted-contact.json'
    dest.write_text(json.dumps(dict(prime=P,results=rows,
        columns=['F-F with anchor mass','F-F with matched mass','normal F-F with anchor mass','normal F-F with matched mass'],
        inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
        (Path(__file__),PACK,SEP,D2,A/'A0012-onepoint-contact.json',W/'B9_weighted_contact.py')}),
        separators=(',',':'))+'\n',encoding='utf-8')
    print(perf_counter()-t,hashlib.sha256(dest.read_bytes()).hexdigest(),flush=True)

if __name__=='__main__':
    main()
