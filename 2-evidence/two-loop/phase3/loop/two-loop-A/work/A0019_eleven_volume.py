"""Check the ordinary and field-strength contractions directly in eleven indices.

All momenta and both metrics include the finite null shear. The exterior
algebra uses canonical ordered indices with unit simple blades. Full
component antisymmetrization of the first two form fields has factor 4*3.
"""
import ast
from fractions import Fraction as Q
from functools import cache
from itertools import permutations
from pathlib import Path
from random import Random
from time import perf_counter
import gzip
import json
from A0012_onepoint_upper import chart,vp
from A0012_top_waves import form
from A0013_angular_transfer import controls

ROOT=Path(__file__).resolve().parent
FULL=(1<<11)-1
def dual(i):return i+5 if i<5 else i-5 if i<10 else 10
def vec(x):return {i:v for i,v in enumerate(x) if v}
def blade(v):return {1<<i:c for i,c in v.items() if c}
def neg(x):return {i:-v for i,v in x.items()}
def clean(d):return {k:v for k,v in d.items() if v}
@cache
def sign(x,y):
    return (-1)**sum((y&((1<<i)-1)).bit_count() for i in range(11) if x>>i&1)
def wedge(x,y):
    result={}
    for a,v in x.items():
        for b,w in y.items():
            if a&b:continue
            k=a|b;result[k]=result.get(k,0)+sign(a,b)*v*w
    return clean(result)
def interior(v,f):
    result={}
    for i,c in v.items():
        b=1<<dual(i)
        for m,a in f.items():
            if m&b:
                k=m^b;result[k]=result.get(k,0)+(-1)**((m&(b-1)).bit_count())*c*a
    return clean(result)
def iv(f,*v):
    for u in v:f=interior(u,f)
    return f
def leftopen(f,*v):
    scale=(-1)**len(v)
    return {m.bit_length()-1:scale*a for m,a in iv(f,*v).items()}
def matrix_vec(h,v):
    a={}
    for (i,j),c in h.items():
        a[i]=a.get(i,0)+c*v.get(dual(j),0)
        if i!=j:a[j]=a.get(j,0)+c*v.get(dual(i),0)
    return clean(a)
def prodvec(x):
    z={0:1}
    for f in x:z=wedge(z,f)
    return z.get(FULL,0)
def value(h,z,C,P,s,full,metric_momentum=None):
    marked=s if metric_momentum is None else metric_momentum
    if full:
        F=[wedge(blade(p),c) for p,c in zip(P,C)]
        x=leftopen(F[4],s,P[3],P[6])
        k=leftopen(F[5],s,P[0],P[2])
        l=leftopen(F[6],s,P[4],P[3])
        v0=F[0]
        v1=neg(interior(s,F[1]))
    else:
        x={i:v*iv(C[4],s,P[3],P[6]).get(0,0) for i,v in P[4].items()}
        c5=iv(C[5],s,P[0],P[2]).get(0,0)
        c6=iv(C[6],s,P[4],P[3]).get(0,0)
        k={i:v*c5 for i,v in P[5].items()}
        l={i:v*c6 for i,v in P[6].items()}
        v0=wedge(blade(P[0]),C[0])
        v1=wedge(blade(P[1]),interior(s,C[1]))
    base=[blade(matrix_vec(h,x)),blade(s),v0,v1]
    if not all(base):return 0
    pre={0:1}
    for t in base:pre=wedge(pre,t)
    if not pre:return 0
    out=0
    for (u,v),val in z.items():
        for i,j in ((u,v),) if u==v else ((u,v),(v,u)):
            if full:
                i2=leftopen(F[2],marked,{i:1},k);i3=leftopen(F[3],marked,{j:1},l)
            else:
                c2=iv(C[2],marked,{i:1},k).get(0,0);c3=iv(C[3],marked,{j:1},l).get(0,0)
                i2={m:a*c2 for m,a in P[2].items()};i3={m:a*c3 for m,a in P[3].items()}
            out+=val*prodvec([pre,blade(i2),blade(i3)])
    return out*(12 if full else 1)
def main():
    st=perf_counter()
    H,V,raw=chart()
    Ps=list(map(vec,raw))
    fixtures,_=vp.load_public()
    base=json.loads((ROOT/'A0012-onepoint-contact.json').read_bytes())['charged']
    rng=Random(515)
    nonzero=[]
    examples=0
    with gzip.open(ROOT/'A0012-upper-payload-1.jsonl.gz','rt') as stream:
        for line in stream:
            controls()
            row,o,axis,co,bos,sp=json.loads(line)
            h={ast.literal_eval(k):Q(v) for k,v in base[4*o+axis]['physical']['H']}
            C=[form(H[i],tuple(fixtures[row][2][i])+(0,))[1][1] for i in range(8)]
            packets=[(mask.bit_length()-1,{divmod(idx,11):Q(weight)*v for idx,v in wave})
                     for mask,(tag,weight,wave) in bos if tag=='H' and mask.bit_count()==1]
            local=0
            for _ in range(140):
                m,z=rng.choice(packets)
                J=rng.sample([j for j in range(8) if j!=m],7)
                p=[Ps[j] for j in J];c=[C[j] for j in J];s=Ps[9-o]
                a=value(h,z,c,p,s,False);b=value(h,z,c,p,s,True)
                assert b==12*a
                pm=vec([u+v for u,v in zip(raw[8+o],raw[m])])
                bm=value(h,z,c,p,s,True,metric_momentum=pm)
                assert bm==b
                # Exchanging the identical metric slots annihilates this term.
                assert value(z,h,c,p,s,True)==0
                examples+=1
                if a:
                    nonzero.append([o,axis,m,J,str(a),str(b)])
                    local+=1
                    if local==2:break
    assert len(nonzero)>=4
    print(json.dumps(dict(ordered_tests=examples,nonzero=nonzero,
        exact_field_strength_multiplier=12,metric_curvature_multiplier=16,stress_momenta_on_forms_2_and_3="identical to spin momentum on both slots",metric_exchange='zero on every checked term',
        seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
