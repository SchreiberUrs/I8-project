"""Exact scalar circulations, their spinor mismatches, and the quadratic normal quotient."""
from fractions import Fraction as F
from itertools import combinations
from hashlib import sha256
from pathlib import Path
import json,sys
from holomorphic_cut_socle import HERE, fixture, rows_for, kernel, normal_linear
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def neg(x):return tuple(-a for a in x)
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def lift(p,q,a,b):
    for i,j in combinations(range(5),2):
        det=p[i]*q[j]-p[j]*q[i]
        if det:
            v=[F(0)]*5
            v[i]=F(a*q[j]-b*p[j],det);v[j]=F(b*p[i]-a*q[i],det)
            assert dot(v,p)==a and dot(v,q)==b
            return tuple(v)
    raise ValueError("nonregular trivalent vertex")
def wedge(u,v):
    return {(i,j):u[i]*v[j]-u[j]*v[i] for i,j in combinations(range(5),2)}
def contraction(p,w):
    v=[F(0)]*5
    for (i,j),c in w.items():v[j]+=p[i]*c;v[i]-=p[j]*c
    return tuple(v)
def check(h,groups):
    x=(2,3,5,7,11);y=(13,17,19,23,29);start=(x,y,neg(add(x,y)))
    paths=[]
    for p,g in zip(start,groups):
        path=[p]
        for i in g:path.append(add(path[-1],h[i]))
        paths.append(path)
    assert not any(map(sum,zip(*(p[-1] for p in paths))))
    flows=((1,0,-1),(0,1,-1));nn=0;nonzero=0;receipt=[]
    for f in flows:
        l=lift(x,y,*f[:2]);r=lift(paths[0][-1],paths[1][-1],*f[:2])
        assert dot(l,paths[2][0])==dot(r,paths[2][-1])==f[2]
        marked=[]
        for j,(path,group) in enumerate(zip(paths,groups)):
            params=[l]+[lift(path[i],h[a],f[j],0) for i,a in enumerate(group)]+[r]
            for p,u,v in zip(path,params,params[1:]):
                delta=add(u,neg(v));assert dot(delta,p)==0
                k=next(i for i in range(5) if p[i])
                n=tuple(F(int(i==k),p[k]) for i in range(5));chi=wedge(n,neg(delta))
                # slash_(p+z e) delta = -z delta = slash_p(z chi) modulo degree two.
                assert contraction(p,chi)==neg(delta)
                nn+=1;nonzero+=int(any(delta))
                marked.append([str(t) for t in delta])
        receipt.append(marked)
    return nn,nonzero,receipt
def run():
    path=HERE/'holomorphic-cut-socle.json';data=json.loads(path.read_bytes())
    out={}
    for name in ('released','seven_in_three','six_in_two'):
        d=data[name];h=d['momenta'];out[name]={}
        for rank,a in d['examples'].items():
            g=a['groups'];n,c,marks=check(h,g)
            k=kernel(rows_for(h,g));linear=normal_linear(k,(2,3,5,7,11),(13,17,19,23,29))
            item=dict(edge_circulation_checks=n,nonzero_mismatches=c)
            if len(k)==1:
                A,B,C=[r[0] for r in linear]
                determinant=(C-A-B)**2-4*A*B
                item.update(linear_coefficients=list(map(str,(A,B,C))),binary_resultant_discriminant=str(determinant))
            out[name][rank]=item
    out['sha256']={f.name:sha256(f.read_bytes()).hexdigest() for f in (path,Path(__file__),HERE/'holomorphic_cut_socle.py')}
    if '--save' in sys.argv:(HERE/'cut-cycle-ward.json').write_text(json.dumps(out,indent=2)+'\n',encoding='ascii')
    print(json.dumps(out,indent=2))
if __name__=='__main__':run()
