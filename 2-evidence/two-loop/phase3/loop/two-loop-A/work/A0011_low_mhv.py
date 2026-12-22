"""Independent marked k1 source by a differentiated four-plane Cauchy contour.
Every angle-zero residue of the extreme ordinary tester has a six-wave MHV child."""
from A0011_low_plane import W,bw,raw,unpack,rays,central,read
from A0010_sew import M
from A0010_angular import controls
import B6_ratjet as F
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import prod
from hashlib import sha256
from pathlib import Path
import numpy as np,json
def br(x,y):return x[0]*y[1]-x[1]*y[0]
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def mul(x,c):return tuple(a*c for a in x)
def sign(values):return (-1)**sum(a>b for i,a in enumerate(values) for b in values[i+1:])
def frames(ss,rs,xi,z,beta):
    ell=[(xi[0]+z,1+z*beta)]+[(u,1) for u in xi[1:]]
    hard=((1,0),(0,1),(-1,-1))
    recoil=[sum(s*e[1]*r[k] for s,e,r in zip(ss,ell,rs))/3 for k in (0,1)]
    rt=[tuple(a-b for a,b in zip(h,recoil)) for h in hard]
    lh=[[F.const(1),F.const(0)] for _ in hard]
    for a in (0,1):
        X,Y=[sum(s*(e[1]*int(a==0)-e[a])*r[k] for s,e,r in zip(ss,ell,rs)) for k in (0,1)]
        for h,d in zip(lh,((2*X-Y)/3,(2*Y-X)/3,-(X+Y)/3)):h[a]+=d
    return lh+ell,rt+list(rs)
@cache
def terms():
    return [(unpack(int(k)),Q(int(v),840)) for k,v in np.load(bw/'B6-3321-r0-c0.npy',allow_pickle=False)]
def flavour(w,i,rho,keep,tt):
    # Pair at (j=3,i), with marked spinor the shared first column.
    rows=[(0,0),(1,0),(2,1)]+[(k,a) for k in range(3,7) for a in (0,1) if (w>>(2*(k-3)+a))&1]
    out=0
    for h,(g,k) in enumerate(rows):
        if k or g not in (3,i):continue
        coef=(-1)**h*(1 if g==3 else -1/rho);labels=[];bits=[]
        for n,(lab,bit) in enumerate(rows):
            if n==h:continue
            if lab==i:
                if not bit:coef=0;break
                coef*=rho;tag=0
            elif lab==3:tag=0
            else:tag=keep.index(lab)+1
            labels.append(tag);bits.append(bit)
        if not coef:continue
        a=[v for v,u in zip(labels,bits) if u==0];b=[v for v,u in zip(labels,bits) if u]
        assert len(a)==2 and len(b)==4
        if len(set(a))<2 or len(set(b))<4:continue
        c=[v for v in range(6) if v not in b]
        out+=coef*sign(bits)*sign(b+c)*br(tt[a[0]],tt[a[1]])*br(tt[c[0]],tt[c[1]])
    return out
def bases(l):
    edges={(i,j):br(l[i],l[j]) for i,j in combinations(range(6),2)}
    def tri(x):return prod(edges[e]**2 for e in combinations(sorted(x),2))
    return [sum(prod(edges[e]**4 for e in g) for g in M.match(tuple(range(6)))),
            sum(tri((0,i,j))*tri([a for a in range(1,6) if a not in (i,j)]) for i,j in combinations(range(1,6),2))]
def run(beta,ss0,rs=None,xi=None,root_calibration=False):
    rs=rays() if rs is None else rs;xi=central.XI if xi is None else xi
    F.setring((2,1));t=F.var(0);u=F.var(1);z0=F.const(0);ss=[t,*[F.const(a)+u*b for a,b in ss0]]
    out=[]
    for i in range(7):
        if i==3:continue
        si=ss[i-3] if i>=3 else F.const(1)
        if not si:continue
        def angle(z):
            l,r=frames(ss,rs,xi,z,beta);return br(l[3],l[i])
        a0=angle(z0);ap=angle(F.const(1));am=angle(F.const(-1));B=(ap-am)/2;A=(ap+am)/2-a0
        assert not F.h(A) and F.h(B)
        z=-a0/B
        for _ in range(4):z=z-(a0+z*(B+z*A))/(B+2*A*z)
        assert not angle(z) and F.h(z)
        l,r=frames(ss,rs,xi,z,beta);h=next(k for k in (0,1) if F.h(l[3][k]))
        rho=F.const(l[i][h])/l[3][h];assert F.h(rho) and not any(a-b for a,b in zip(l[i],mul(l[3],rho)))
        rt=[mul(v,ss[k-3]) if k>=3 else v for k,v in enumerate(r)]
        keep=[k for k in range(7) if k not in (3,i)]
        ll=[l[3]]+[l[k] for k in keep]
        tt=[add(mul(rt[i],rho),rt[3])]+[rt[k] for k in keep]
        assert all(not sum(l[a]*r[b] for l,r in zip(ll,tt)) for a in (0,1) for b in (0,1))
        R={w:flavour(w,i,rho,keep,tt) for ws,_ in terms() for w in ws}
        trace=sum(prod(R[w] for w in ws)*q for ws,q in terms())
        # m/t=-si*<j i>[j i], and the true residue is -t^2 si^2 rho^2 [i j]^2.
        # The minus from -Res(f/z) leaves the displayed minus after differentiating m.
        pre=-si*rho**2*br(r[3],r[i])/(z*(B+2*A*z))
        b0,b1=bases(ll);row=[pre*trace*v for v in (-12*b1,12*(b1-b0))]
        out.append((i,row,[q/z for q in row]))
    vals=[[sum((r[g][k] for r in out),F.const(0)) for k in range(2)] for g in (1,2)]
    if root_calibration:return {i:{'first':[str(F.const(q).v[F.coords.index((1,0))]) for q in a]} for i,a,b in out}
    return [[list(map(str,F.const(q).v)) for q in v] for v in vals]
def mod(x):
    x=Q(x);return x.numerator*pow(x.denominator,-1,65537)%65537
def main():
    controls();finite=[(k,0) for k in (2,3,5)];rr=run(0,finite)
    old=read(W/'A0011-low-plane.json');assert [mod(q[2]) for q in rr[0]]==old['raw_minimal'],(rr,old)
    assert [mod(q[4]) for q in rr[1]]==old['raw_first_derivative']
    ff=[];target=[]
    for b in (1,2,-2):
        v=run(b,finite);assert [q[2] for q in v[0]]==[q[2] for q in rr[0]]
        assert [q[4] for q in v[1]]==[q[4] for q in rr[1]],(b,v[1],rr[1])
        a=run(b,[(0,0),(0,0),(0,1)])
        ff.append([q[3] for q in a[0]]);target.append([q[5] for q in a[1]])
    assert len(set(map(tuple,ff)))==len(set(map(tuple,target)))==1
    return dict(finite_spectator_check=rr,reference_directions=[1,2,-2],low_minimal_MHV=ff[0],low_first_velocity_MHV=target[0],
                other_homogeneous_and_full_GX_zero=read(W/'A0010-graviton-lower.json')['fits'],
                sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'A0011-low-plane.json',W/'A0010-graviton-lower.json',bw/'B6-3321-r0-c0.npy')})
if __name__=='__main__':print(json.dumps(main(),indent=1))

