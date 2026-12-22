"""A common regular fixed-plane conic and 19 rational nodes resolving every first-attachment angular function."""
from clebsch_angular_boundary import *
from clebsch_regular_fourier import bad
from itertools import combinations
from random import Random
from math import gcd
def det3(x,y,z):return sum(a*b for a,b in zip(x,cross(y,z)))
def cross(x,y):return (x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0])
def primitive(x):
    v=tuple(int(c) for c in x);g=gcd(*v)
    if next(z for z in v if z)<0:g=-g
    return tuple(z//g for z in v)
def allplanes(d):
    base=np.array(BAS,np.int64);P=[];I=set();modes=set()
    for i,(g,k) in enumerate(d['support']):
        m,n=map(tuple,d['margins'][g]);V=np.array(d['frames'][str(k)],np.int64);_,_,ss=bad(V,m,n)
        mp=d['center_maps'][i];f=list(map(Q,mp['ell']));de=lcm(*(x.denominator for x in f))
        z=ss*de+(ss@np.array([int(x*de) for x in f]))[:,None]*np.array(mp['delta'])[None,:];P.append((z@base.T,de))
        h,_=params(d,i,1009)
        hs={primitive([v*lcm(*(x.denominator for x in row)) for v in row]) for row in h}
        modes.update(hs)
        for a,b in combinations(hs,2):I.add(primitive(cross(a,b)))
    return P,I,modes
def build(p=1009):
    file=hc.HERE/'clebsch-regular-detector.json';assert sha256(file.read_bytes()).hexdigest()=='da3cd93d9842a8134cb48a281bca176f28fa7501668e6f605aaae2ffcaa7776e'
    d=json.loads(file.read_bytes());P,I,modes=allplanes(d);c0=(21,15,-19);rng=Random(921774)
    for _ in range(2000):
        c1=(0,rng.randint(-40,40),rng.randint(-40,40));c2=(0,rng.randint(-40,40),rng.randint(-40,40))
        if not det3(c0,c1,c2):continue
        def num(z):
            x,y,w=det3(z,c1,c2),det3(c0,z,c2),det3(c0,c1,z)
            return x*w-y*y
        if all(num(x) for x in I):break
    else:raise RuntimeError('no transverse conic')
    # Insist that every singleton denominator also remains a unit at the selection prime for the finite-field read check.
    vs=np.array(sorted(modes),np.int64);out=[];low=None
    for t in (k for j in range(300) for k in ([0] if j==0 else [j,-j])):
        v=np.array([x+t*y+t*t*z for x,y,z in zip(c0,c1,c2)],np.int64)
        if not np.all(vs@v%p):continue
        absmin=min(Q(int(abs(Z@v).min()),de) for Z,de in P)
        if not absmin:continue
        low=absmin if low is None else min(low,absmin);out.append(t)
        if len(out)==19:break
    assert len(out)==19 and out[0]==0
    print('conic',c0,c1,c2,'nodes',out,'proper subset margins per node',sum(len(z) for z,de in P),'min abs mass squared',2*low,'distinct intersections',len(I),flush=True)
    return c0,c1,c2,out
def nodal(c0,c1,c2,t):return np.array([a+t*b+t*t*c for a,b,c in zip(c0,c1,c2)],np.int64)
def shifts(d,i,p,conic):
    c0,c1,c2,nodes=conic;hs,hr=params(d,i,p);groups={}
    for k,h in enumerate(hs):groups.setdefault(tuple(h),k)
    basis=[];dual=[]
    for h,k in groups.items():
        b=hr[k];a=next(j for j,x in enumerate(b) if x)
        for j in range(3):
            if j!=a:basis.append((a,j,b))
    F=[]
    for t in nodes[1:]:
        co=nodal(c0,c1,c2,t)
        # v=co/(b.co) - c0 lies in ker(b). In the basis b_a e_j - b_j e_a the coefficient is v_j / b_a.
        F.append([((int(co[j])*pow(int(co@b%p),-1,p)-int(c0[j]))*pow(int(b[a]),-1,p))%p for a,j,b in basis])
    return np.array(F,np.int64)
if __name__=='__main__':build()

