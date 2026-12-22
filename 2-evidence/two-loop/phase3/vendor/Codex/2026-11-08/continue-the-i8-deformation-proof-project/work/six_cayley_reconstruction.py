"""Sym^4 residual seven-transverse-spin Cayley component of A6 at weight 14."""
from itertools import combinations
from fractions import Fraction as Q
from pathlib import Path
import json,random
import six_mhv_reconstruction as m
def lincomb(cs,vs):
    return tuple(sum(c*v[i] for c,v in zip(cs,vs)) for i in range(len(vs[0])))
def dot(a,b):
    return sum(v*w for v,w in zip(a,b))
def residual_vector(l,t):
    # q_lambda wedge r equals the Hodge-dual two-row square bracket.
    ij=next(p for p in combinations(range(5),2) if m.br(l[p[0]],l[p[1]]))
    i,j=ij;r=[Q(0)]*5
    for k in range(5):
        if k not in ij:
            b,c=tuple(x for x in range(5) if x not in (i,j,k))
            ids=(i,j,k,b,c);sg=(-1)**sum(x>y for h,x in enumerate(ids) for y in ids[h+1:])
            r[k]=sg*m.br(t[b],t[c])/m.br(l[i],l[j])
    assert all(not dot(r,row) for row in zip(*t))
    return r
def dual(l,t):
    # Dual of ker(tilde)/lambda. Two chosen representatives modulo the rows of tilde.
    n=len(l);return [m.conserved(l,[Q(i==j) for i in range(n-2)]) for j in range(n-2)]
def vector_shift(t,u,rnd):
    basis=[m.conserved(t,[Q(i==j) for i in range(len(t)-2)]) for j in range(len(t)-2)]
    weights=[dot(u,b) for b in basis];j=next(i for i,x in enumerate(weights) if x)
    c=[Q(rnd.randrange(-15,16)) for _ in weights];c[j]=0
    c[j]=-dot(c,weights)/weights[j];return lincomb(c,basis)
def middle(l,t,u,seed,order=2,detail=False):
    rnd=random.Random(seed);a=vector_shift(t,u,rnd);chi=tuple(Q(v) for v in rnd.sample(range(-8,10),2))
    assert not dot(a,u) and all(not dot(row,u) for row in zip(*l))
    zlist=[];parts=[]
    for i,j in combinations(range(6),2):
        h=m.br(l[i],l[j]);dh=a[i]*m.br(chi,l[j])+a[j]*m.br(l[i],chi);z=-h/dh
        if z in zlist:raise ValueError
        zlist.append(z);r=m.br(chi,l[j])/m.br(chi,l[i])
        ll=[m.add(b,m.scale(chi,z*d)) for b,d in zip(l,a)]
        assert ll[j]==m.scale(ll[i],r)
        keep=[k for k in range(6) if k not in (i,j)]
        ls=[ll[i]]+[ll[k] for k in keep];ts=[m.add(t[i],m.scale(t[j],r))]+[t[k] for k in keep]
        us=[u[i]+r*u[j]]+[u[k] for k in keep]
        pol=dot(us,residual_vector(ls,ts))**4
        mul=-Q(4,3)*(m.af.data(ls,ts)[2]/3 if order==2 else 1)
        parts.append(m.br(t[i],t[j])/(h*r*r)*mul*pol)
    if detail:return parts,zlist
    return sum(parts)
def evaluate(l,t,u,seed,order=2,detail=False):
    for j in range(100):
        try:return middle(l,t,u,seed+41*j,order,detail)
        except (ZeroDivisionError,ValueError):pass
    raise ValueError('no regular middle shift')
def main():
    rec=[]
    for seed in range(131,145):
        try:l,t=m.frame(6,seed)
        except (ZeroDivisionError,ValueError):continue
        ds=dual(l,t);u=lincomb((2,-3,5,7),ds);v=lincomb((-4,13,-7,11),ds)
        if not any(dot(v,a)*dot(u,b)!=dot(v,b)*dot(u,a) for a,b in combinations([m.conserved(t,[Q(i==j) for i in range(4)]) for j in range(4)],2)):continue
        data={}
        for order in (1,2):
            vals=[]
            for j in range(6):
                u0=lincomb((1,j),(u,v))
                parts,zs=evaluate(l,t,u0,118,order,True);value=sum(parts)
                assert value==evaluate(l,t,u0,713,order)
                assert not sum(a*z for a,z in zip(parts,zs))
                # u is a covector modulo the square-spinor rows.
                shifted=lincomb((1,3,-5),(u0,*zip(*t)))
                assert evaluate(l,t,shifted,92,order)==value
                vals.append(value)
            assert sum((-1)**j*c*x for j,(c,x) in enumerate(zip((1,5,10,10,5,1),vals)))==0
            data[str(order)]=list(map(str,vals))
        rec.append(dict(seed=seed,values=data))
        if len(rec)==3:break
    print('six-wave Cayley frames',len(rec),'orders 1/2; affine quartic, shift and dual tests',flush=True)
    assert len(rec)==3
    (Path(__file__).parent/'six-cayley-reconstruction.json').write_text(json.dumps(rec,indent=1))
if __name__=='__main__':main()
