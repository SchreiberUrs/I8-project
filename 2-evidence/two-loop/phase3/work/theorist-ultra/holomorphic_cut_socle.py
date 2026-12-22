"""Exact incidence ranks and normal cut rings for ordinary ten-cubic theta cuts."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import gcd
from pathlib import Path
import ast,json,sys
HERE=Path(__file__).resolve().parent
REF=HERE.parent/'two-loop-strategy'/'verify_theta_fixture.py'
def fixture():
    src=ast.parse(REF.read_text(encoding='utf-8-sig'))
    return next(ast.literal_eval(q.value) for q in src.body if isinstance(q,ast.Assign) and q.targets[0].id=='FIXTURE')
def complete(h):
    return tuple(tuple(v)+(0,) for v in h)+((0,0,0,0,1),tuple(-sum(v[i] for v in h) for i in range(4))+(-1,))
def primitive(v):
    g=gcd(*v)
    return tuple(x//g for x in v) if g else tuple(v)
def echelon(rows):
    red={}
    for v in rows:
        for i,w in sorted(red.items()):
            a=v[i]
            if a:v=primitive([w[i]*x-a*y for x,y in zip(v,w)])
        if any(v):
            i=next(j for j,x in enumerate(v) if x);red[i]=v
    return red
def kernel(rows):
    r=echelon(rows);out=[]
    for f in sorted(set(range(10))-set(r)):
        a=[Q(int(j==f)) for j in range(10)]
        for j,w in sorted(r.items(),reverse=True):
            a[j]=-sum((v*x for v,x in zip(a[j+1:],w[j+1:])),Q(0))/w[j]
        assert all(sum(x*y for x,y in zip(a,w))==0 for w in rows)
        out.append(a)
    return out
def rows_for(h,groups):
    return [tuple((0 if a==1 else v) for v in h[i])+tuple((0 if a==0 else v) for v in h[i]) for a,g in enumerate(groups) for i in g]
def normal_linear(kernel_basis,x,y):
    def dot(u,v):return sum(a*b for a,b in zip(u,v))
    return [[2*dot(x,k[:5]) for k in kernel_basis],[2*dot(y,k[5:]) for k in kernel_basis],
            [2*dot([a+b for a,b in zip(x,y)],[a+b for a,b in zip(k[:5],k[5:])]) for k in kernel_basis]]
def count(h):
    counts={};examples={}
    for shape in ((0,5,5),(1,4,5),(2,3,5),(2,4,4),(3,3,4)):
        hist=Counter();labels=set(range(10))
        for g1 in combinations(range(10),shape[0]):
            rest=sorted(labels-set(g1))
            for g2 in combinations(rest,shape[1]):
                groups=(g1,g2,tuple(sorted(set(rest)-set(g2))));rows=rows_for(h,groups)
                d=len(echelon(rows));hist[d]+=1
                if d not in examples:
                    k=kernel(rows);x=(2,3,5,7,11);y=(13,17,19,23,29)
                    linear=normal_linear(k,x,y)
                    examples[d]=dict(groups=groups,normal_rows=[[str(v) for v in w] for w in linear],nullity=len(k))
        counts[str(shape)]={str(i):hist[i] for i in sorted(hist)}
    return counts,examples
def two_quadrics_demo():
    # For the exact length-four CI z^2=-A v,w^2=-B v, 2zw=-(C-A-B)v.
    # A=B=1,C=3. In basis (1,z,w,v), multiplication by z and w kills only Q*v jointly.
    z=((0,0,0,0),(1,0,0,0),(0,0,0,0),(0,-1,Q(-1,2),0))
    w=((0,0,0,0),(0,0,0,0),(1,0,0,0),(0,Q(-1,2),-1,0))
    return 4-len(echelon([tuple(int(2*x) for x in r) for r in z+w]))
def run():
    old=fixture(); h=old[:8]
    seven=complete([(1,0,0,0),(0,1,0,0),(0,0,1,0),(1,1,1,0),(1,-1,2,0),(2,1,-1,0),(-1,1,1,0),(1,0,1,1)])
    six=complete([(1,0,0,0),(0,1,0,0),(1,1,0,0),(1,-1,0,0),(2,1,0,0),(-1,2,0,0),(1,0,1,0),(0,1,0,1)])
    result={}
    for name,hs in [('released',old),('seven_in_three',seven),('six_in_two',six)]:
        assert not any(map(sum,zip(*hs)))
        cs,ex=count(hs);ranks=Counter()
        for c in cs.values():ranks.update(c)
        print(name,dict(sorted(ranks.items())),flush=True)
        result[name]=dict(momenta=hs,counts=cs,examples=ex)
    assert sum(c.get('10',0) for c in result['released']['counts'].values())==2112
    assert max(result['seven_in_three']['examples'])==9 and max(result['six_in_two']['examples'])==8
    assert two_quadrics_demo()==1
    result['provenance']={f.name:sha256(f.read_bytes()).hexdigest() for f in (REF,Path(__file__))}
    if '--save' in sys.argv:(HERE/'holomorphic-cut-socle.json').write_text(json.dumps(result,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':run()

