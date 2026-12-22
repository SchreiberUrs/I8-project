"""Four-dimensional chiral and soft-order controls on initialized GX walls.
On a 3|4 cut at chiral degree 28, only the middle, degree-20 Cayley five-
wave amplitude enters. Each flavour uses two angle incidences or the
Hodge-dual square incidences on its side. All numbers are rational."""
from A0010_sew import F,M,controls,np
from itertools import combinations,product
import A0010_rect as R
from math import prod
import json
import seven_six_dimensional_triple_map as T
br=T.m.br
def lift(x):return R.const(F(x))
def shift(v,n):
    t=list(R.const(v).v);assert not any(t[:n])
    return R.Q(tuple(t[n:]+[0]*n))
def zerostep(v):
    return next((i for i,q in enumerate(R.const(v).v) if q),99)
def node(side,rhos,xi,right):
    # Exact on-shell seven-wave frame, hard dots fixed to the standard triple.
    left=[(F(x),F(1)) for x in xi];hard=[(F(1),F(0)) for _ in range(3)]
    for i in (0,1):
        hard[i]=tuple(hard[i][m]-sum(s*r[i]*v[m] for s,r,v in zip(rhos,right,left)) for m in (0,1))
    l=hard+left;t=[(F(1),F(0)),(F(0),F(1)),(F(-1),F(-1))]+[tuple(s*x for x in q) for s,q in zip(rhos,right)]
    def mass(A):return sum(br(l[i],l[j])*br(t[j],t[i]) for i,j in combinations(A,2))
    return l,t,mass(side)
def pairframe(side,xi,rs,scales,pivot=None):
    R.D=(12,);rho=R.variable(1)
    step=2 if min(side)>=3 or max(side)<3 else 1
    sol=None
    for j in (range(4) if pivot is None else (pivot,)):
        z=list(scales);z[j]=0
        _,_,m=node(side,[rho*x for x in z],xi,rs);z[j]=1
        _,_,p=node(side,[rho*x for x in z],xi,rs)
        s=shift(p-m,step)
        if not R.h(s):continue
        c=-shift(m,step)/s
        if pivot is None and not R.h(c):continue
        z[j]=c;sol=j,z;break
    if sol is None:raise ValueError('no regular wall pivot')
    j,z=sol;l,t,m=node(side,[rho*x for x in z],xi,rs)
    assert not any(R.const(m).v[:10])
    moms=[[sum(l[i][a]*t[i][b] for i in side) for b in (0,1)] for a in (0,1)]
    soft=all(i>=3 for i in side) or max(side)<3
    mat=[[shift(q,1) if soft else R.const(q) for q in rr] for rr in moms]
    u=next((k for k in (0,1) if R.h(mat[0][k])),None)
    if u is None:raise ValueError('fused line at infinity in this coordinate')
    p=(lift(1),mat[1][u]/mat[0][u]);d=tuple(mat[0][i]*(rho if soft else 1) for i in (0,1))
    assert all(not any(R.const(p[a]*d[b]-moms[a][b]).v[:10]) for a,b in product((0,1),repeat=2))
    tail=[i for i in range(7) if i not in side]
    return (list(side),[l[i] for i in side]+[p],[t[i] for i in side]+[tuple(-q for q in d)]),(tail,[p]+[l[i] for i in tail],[d]+[t[i] for i in tail])
def tuplepol(legs,occ,square):
    _,l,t=legs;ids=[i for i,x in enumerate(occ) if x];m=len(l)
    if square:
        c=[i for i in range(m) if i not in ids]
        assert len(c)==2
        s=(-1)**sum(i>j for i in ids for j in c)
        return s*br(t[c[0]],t[c[1]])
    assert len(ids)==2
    return br(l[ids[0]],l[ids[1]])
def pols(side):
    labels=side[0];a=side[1];b=side[2]
    return [br(a[i],a[j])*br(b[j],b[i]) for i,j in combinations(range(len(a)),2)]
def data(side,xi,rs,sc):
    l,r=pairframe(side,xi,rs,sc)
    # Any three among the four equivalent scattering masses give stu if
    # the selected three forms meet all three channels at one endpoint.
    m=pols(l);pi=m[0]*m[1]*m[2];p3=sum(a**3 for a in pols(r))/3
    ex=[];exs=[]
    for b in (0,1):
        fs=[]
        for bits in range(16):
            occ=[0,0,1]+[int(bits>>i&1) for i in range(4)]
            ll=[occ[i] for i in l[0]];inside=2-sum(ll)
            if inside not in (0,1):continue
            rr=[1-inside]+[occ[i] for i in r[0]]
            if sum(rr)!=2+b:continue
            v=tuplepol(l,ll+[inside],b)*tuplepol(r,rr,b);fs.append((zerostep(v),bits))
        n=min(v for v,q in fs);ex.append(n);exs.append([q for v,q in fs if v==n])
    bare=4*sum(ex)
    return dict(split=l[0],flavour_orders=ex,flavour_masks_at_minimum=exs,R4_R5_orders=bare,
                D4_R5_order=min(99,bare+zerostep(pi)),R4_D5_order=min(99,bare+zerostep(p3)))
def check():
    controls(); checks=[]
    for seed in [137,428]:
        l,t=T.m.frame(4,seed);f=T.m.f4(l,t,1)
        assert f==(br(t[0],t[1])/br(l[2],l[3]))**4
        l,t=T.m.frame(5,seed);v=T.c4.residual_vector(l,t)
        for a,b,c in combinations(range(5),3):
            d,e=(i for i in range(5) if i not in (a,b,c))
            sg=(-1)**sum(i>j for i in (a,b,c) for j in (d,e))
            assert br(l[a],l[b])*v[c]-br(l[a],l[c])*v[b]+br(l[b],l[c])*v[a]==sg*br(t[d],t[e])
        checks.append(seed)
    xi=[0,2,-1,3];rs=[(1,3),(2,-3),(3,1),(-1,2)];out=[]
    for side in combinations(range(7),3):
        for sc in [(1,-2,3,4),(3,1,-2,5),(2,1,3,5)]:
            try:ret=data(side,xi,rs,sc);break
            except ValueError:pass
        else:raise ValueError(side)
        ret['scale_fixture']=sc;out.append(ret)
    return dict(exact_frame_controls=checks,all_35_splits=out)
if __name__=='__main__':print(json.dumps(check(),separators=(',',':')))

