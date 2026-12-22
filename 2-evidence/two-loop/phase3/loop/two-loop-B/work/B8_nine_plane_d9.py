"""Place every regular released D9 cut ray, with its full spin frame, on the same nondegenerate rational nine-plane."""
from pathlib import Path
from fractions import Fraction as Q
from functools import reduce
from math import gcd
from hashlib import sha256
from zipfile import ZipFile
import json
from B7_3330_high import fmpz_mat
W=Path(__file__).resolve().parent
PUB=W.parents[3]/'I8'
PACK=PUB/'2-evidence/provenance/collab/certificates/order3-diagnostics/ordinary-transfer/D9-ordinary-ten-wave.zip'
def add(x,y,t=1):return tuple(a+t*b for a,b in zip(x,y))
def sc(x,v):return tuple(x*b for b in v)
def inner(x,y):return sum(x[i]*y[5+i]+x[5+i]*y[i] for i in range(5))
def reflect(x,w):return add(x,w,-2*Q(inner(x,w),inner(w,w)))
def unit(i):return tuple(int(t==i) for t in range(10))
def canonical(v):
    g=reduce(gcd,map(abs,v));assert g
    if next(x for x in v if x)<0:g=-g
    return tuple(x//g for x in v)
def mat_normal(h,v):
    a=[list(vv)+list(hh) for hh,vv in zip(h,v)]
    n=[(-1)**j*int(fmpz_mat([r[:j]+r[j+1:] for r in a[:9]]).det()) for j in range(10)]
    n=canonical(n)
    assert all(sum(x*y for x,y in zip(n,r))==0 for r in a)
    return n
def plane(g,cut,slopes):
    h=[add(x,y) for x,y in zip(g['center'],g['hard_velocity'])]
    A,B=canonical(slopes)
    v=[add(sc(B,x),y,-A) for x,y in zip(g['at_one_dual_a'],g['at_one_dual_b'])]
    n=mat_normal(h,v);D=inner(n,n)
    if not D:return dict(null_normal=True,normal=n,ray=[B,-A])
    # n(t)=(n_L,t*n_R) is perpendicular to all h+t*v. Choose radius making its norm 2.
    radius=Q(2,D);m=add(unit(4),unit(9));N=tuple(n[:5])+sc(radius,n[5:]);assert inner(N,N)==2
    if inner(N,m)==2:N=sc(-1,N)
    w=add(N,m,-1);d=inner(w,w);assert d
    # b lies in the target H9 and has the same norm as w, so bw/d is a rational Spin lift.
    b=add(unit(0),unit(5),d/2)
    assert inner(b,b)==d and inner(b,m)==0
    rot=lambda x:reflect(reflect(x,w),b)
    assert rot(N)==m
    p=[tuple(x)+sc(radius,y) for x,y in zip(h,v)];images=[rot(q) for q in p]
    assert all(inner(q,m)==0 and inner(q,q)==0 for q in images) and all(sum(c)==0 for c in zip(*images))
    assert all(inner(p[i],p[j])==inner(images[i],images[j]) for i in range(10) for j in range(i))
    branch=tuple(map(sum,zip(*(images[i] for i in cut))))
    assert inner(branch,branch)==0
    return dict(normal=n,norm=str(D),radius=str(radius),ray=[B,-A],reflection_sign_at_radius=(1 if N==tuple(n[:5])+sc(radius,n[5:]) else -1),
        reflection_length=str(d),cut=cut)
def main():
    with ZipFile(PACK) as z:
        raw=z.read('d9-ordinary-cut-coverage.json');doc=json.loads(raw)
        src=json.loads(z.read('d9-mixed-result.json'))
    assert len(doc['geometries'])==1
    g=doc['geometries'][0];out=[plane(g,c,s) for c,s in zip(doc['cuts'],g['slopes'])]
    good=sum(not x.get('null_normal',False) for x in out)
    digest=sha256(str(src['physical_value']).encode()).hexdigest()
    p=W/'B8-nine-plane-d9.json';p.write_text(json.dumps(dict(rows=out,nondegenerate=good,total=len(out),flag='Witt10, fixed H9=(e5+f5)^perp in Witt10; ambient 11th direction retained on all testers',
        coverage_sha256=sha256(raw).hexdigest(),source_integer_sha256=digest,integer_mod1009=int(src['physical_value'])%1009,
        inputs={Path(__file__).name:sha256(Path(__file__).read_bytes()).hexdigest(),PACK.name:sha256(PACK.read_bytes()).hexdigest()}),separators=(',',':'))+'\n')
    print('regular fixed nine-planes',good,len(out),'source',digest,int(src['physical_value'])%1009,'receipt',sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
