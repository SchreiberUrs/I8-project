"""Independent all-integer top-contact contraction on both charged orientations and 231 trace rows."""
from fractions import Fraction as Q
from itertools import combinations
from math import lcm
from pathlib import Path
from functools import cache
from time import perf_counter
from zipfile import ZipFile
import hashlib
import gzip
import json
import numpy as np
from B8_nine_plane_d9 import W,PACK
from B9_weighted_contact import SEP,D2

A=W.parents[1]/'two-loop-A/work'
D=10
def sg(t):
    return (-1)**sum(a>b for i,a in enumerate(t) for b in t[i+1:])
def dual(i):return (i+5)%10
def inn(x,y):return sum(c*y[dual(i)] for i,c in enumerate(x))
def neutral(h,a):
    ans={}
    for w in combinations(range(5),3):
        left=sorted(set(range(5))-set(w))
        i,j=left
        v=sg((i,j)+w)*(h[i]*int(j==a)-h[j]*int(i==a))
        if v:ans[tuple(j+5 for j in w)]=v
    return ans
def as_dict(raw,den):
    return {tuple(i for i in range(D) if int(k)>>i&1):int(Q(s)*den) for k,s in raw}
def strength(v,c):
    out={}
    for i,n in enumerate(v):
        if n:
            for w,q in c.items():
                if i not in w:
                    t=(i,)+w;k=tuple(sorted(t));out[k]=out.get(k,0)+sg(t)*n*q
    return {k:v for k,v in out.items() if v}
def inner_forms(x,y):
    total=0
    for a,v in x.items():
        w=tuple(dual(i) for i in a)
        total+=v*sg(w)*y.get(tuple(sorted(w)),0)
    return total
def normal_pair(f,n,q):
    # Independent direct 2-by-2 minors of each exterior four-vector.
    res={}
    for w,val in f.items():
        for a,b in combinations(range(4),2):
            i=dual(w[a]);j=dual(w[b])
            d=n[i]*q[j]-n[j]*q[i]
            if d:
                rest=tuple(t for k,t in enumerate(w) if k not in (a,b))
                res[rest]=res.get(rest,0)+val*(-1)**(a+b-1)*d
    return {k:v for k,v in res.items() if v}
def matchings(labels):
    if not labels:
        yield ()
        return
    a=labels[0]
    for i,b in enumerate(labels[1:],1):
        for later in matchings(labels[1:i]+labels[i+1:]):
            yield ((a,b),)+later
def solve():
    with ZipFile(PACK) as z:
        hard=json.loads(z.read('d9-ordinary-cut-coverage.json'))['geometries'][0]['center']
        ref=json.loads(gzip.decompress(z.read('d9-fixed-inputs.json.gz')))
    c=sum(int(w)*(Q(int(t),int(ref['mixed_denominator']))-Q(v))
          for w,t,v in zip(ref['raw_integer_covector'],ref['mixed_numerators'],ref['raw_D_reference']))
    assert hashlib.sha256(str(c).encode()).hexdigest()=='c406634df10698e96a124fabbbd43597836eec2ec05fb922325782b814a839b1'
    with ZipFile(SEP) as z:fixtures=json.loads(z.read('compact-fixed-reference-tests.json'))['fixtures']
    with ZipFile(D2) as z:weights=list(map(int,json.loads(z.read('d2-source-only-dual.json'))['raw_integer_covector']))
    retained=[i for i,v in enumerate(weights) if v]
    data=json.loads((A/'A0012-onepoint-contact.json').read_bytes())['charged']
    sectors=[(j,r) for j in retained for r in range(len(data))]
    n=[-1,-2,-3,-5,-1,0,0,0,0,1];sw=[-5,6,-5,6,0]
    p=[tuple([22*b for b in h]+[int(i==8)*x-int(i==9)*x for x in sw]) for i,h in enumerate(hard)]
    assert all(inn(v,v)==inn(v,n)==0 for v in p) and inn(n,n)==-2
    scales=[1]*10;forms=[];values=[]
    for i in range(10):
        if i<8:
            basis=[neutral(hard[i],k) for k in range(4)]
            evals=[[int(t) for t in fixtures[j][2][i]] for j,r in sectors]
        else:
            raw=[z['charged_C'] if 8+z['orientation']==i else z['physical']['C'] for z in data]
            assert all(int(k)<1024 for wave in raw for k,t in wave)
            scales[i]=lcm(*(Q(v).denominator for z in raw for k,v in z))
            basis=[as_dict(z,scales[i]) for z in raw]
            evals=[[int(a==r) for a in range(8)] for j,r in sectors]
        forms.append([strength(p[i],v) for v in basis]);values.append(np.asarray(evals,dtype=object))
    def evaluate(i,j,x,y):
        mat=np.asarray([[inner_forms(a,b) for b in y] for a in x],dtype=object)
        return ((values[i]@mat)*values[j]).sum(axis=1)
    def facs(i,j,f):
        return evaluate(i,j,f[i],f[j])
    cw=[Q(weights[j])*Q(data[r]['trace_over_lift_volume']) for j,r in sectors]
    den=lcm(*(z.denominator for z in cw))
    ww=np.asarray([int(z*den) for z in cw],dtype=object)
    tot=0;anchors=0;parts=[]
    for a in range(10):
        norm=[[normal_pair(f,n,p[a]) for f in waves] for waves in forms]
        ed={(i,j):facs(i,j,norm) for i,j in combinations(range(10),2) if a not in (i,j)}
        for b in range(10):
            if b==a or not inn(p[a],p[b]):continue
            ab=facs(a,b,forms)
            if not ab.any():continue
            leave=tuple(i for i in range(10) if i not in (a,b))
            z=np.zeros(len(sectors),dtype=object)
            for pairs in matchings(leave):
                first,second,third,fourth=pairs
                z+=ed[first]*ed[second]*ed[third]*ed[fourth]
            value=int(ww@(ab*z))*inn(p[a],p[b])
            tot+=value;anchors+=1
            if value:parts.append([a,b,str(value)])
    # Ten F momenta and ten further derivatives; four normal inverse metrics.
    q=Q(tot,den*22**20*scales[8]*scales[9]*(-2)**4)
    mod=lambda v,p:v.numerator*pow(v.denominator,-1,p)%p
    assert q and mod(q,1009)==572
    dest=W/'B10-contact-exact.json'
    dest.write_text(json.dumps(dict(raw_upper=str(q),c=str(c),raw_upper_over_archived_c=str(q/c),
        residues={str(p):mod(q,p) for p in (1009,1013,65537)},anchor_evaluations=anchors,
        nonzero_anchor_sums=parts,external_products=len(sectors),
        inputs={u.name:hashlib.sha256(u.read_bytes()).hexdigest() for u in
           (Path(__file__),PACK,SEP,D2,A/'A0012-onepoint-contact.json',W/'B10-adapted-contact.json')}),
        separators=(',',':'))+'\n',encoding='utf-8')
    print('products',len(sectors),'nonzero anchors',len(parts),'raw residues',[mod(q,p) for p in (1009,1013,65537)],
          'SHA256',hashlib.sha256(dest.read_bytes()).hexdigest(),flush=True)

if __name__=='__main__':
    solve()
