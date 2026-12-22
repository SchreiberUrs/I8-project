"""Four-plane, six-wave outer-helicity amplitudes from their physical pair poles."""
from fractions import Fraction as Q
from itertools import combinations,permutations
from pathlib import Path
import sys,json,random
BASE=Path(__file__).resolve().parents[3]/'i8u4/project/work/continuation-until-notice-2026-11-04/agent2-new/agent1/affine-origin-input/agent-1-unique-fivepoint-amplitude'
sys.path.insert(0,str(BASE))
import amplitude_formula as af
ROOT=Path(__file__).resolve().parent
def br(a,b):
    return a[0]*b[1]-a[1]*b[0]
def s(l,t,i,j):
    return br(l[i],l[j])*br(t[j],t[i])
def scale(a,k):
    return tuple(k*v for v in a)
def add(a,b):
    return tuple(v+w for v,w in zip(a,b))
def conserved(t,tail):
    a=tuple(-sum(x*v[i] for x,v in zip(tail,t[2:])) for i in range(2))
    d=br(t[0],t[1]);return [br(a,t[1])/d,br(t[0],a)/d]+list(tail)
def frame(n,seed):
    rnd=random.Random(seed)
    t=[tuple(Q(z) for z in rnd.sample(range(-11,13),2)) for i in range(n)]
    tail=[[Q(rnd.randrange(-8,9)) for _ in range(n-2)] for i in range(2)]
    l=list(zip(*(conserved(t,u) for u in tail)))
    if any(not br(l[i],l[j])*br(t[i],t[j]) for i,j in combinations(range(n),2)):raise ValueError
    return l,t
def f4(l,t,order):
    f=s(l,t,0,1)*af.parketaylor(l,(0,1,2,3))*af.parketaylor(l,(0,1,3,2))
    pi=s(l,t,0,1)*s(l,t,0,2)*s(l,t,0,3)
    return f*pi**order
def f5(l,t,order):
    h=af.H(l,t,0)
    if order==0:return -2*h
    g=af.H(l,t,1)
    if order==1:return 2*g
    _,_,p,d=af.data(l,t);return 2*(p*g/3+d*h)
def recursive(l,t,order,lower,seed,detail=False):
    n=len(t);rnd=random.Random(seed)
    a=conserved(t,[Q(rnd.randrange(-13,15)) for i in range(n-2)])
    chi=tuple(Q(v) for v in rnd.sample(range(-8,10),2))
    parts=[];zs=[]
    for i,j in combinations(range(n),2):
        h=br(l[i],l[j]);dh=a[i]*br(chi,l[j])+a[j]*br(l[i],chi)
        z=-h/dh
        if z in zs:raise ValueError
        zs.append(z)
        ll=[add(u,scale(chi,z*b)) for u,b in zip(l,a)]
        r=br(chi,l[j])/br(chi,l[i]);assert ll[j]==scale(ll[i],r)
        keep=[k for k in range(n) if k not in (i,j)]
        m=[ll[i]]+[ll[k] for k in keep]
        u=[add(t[i],scale(t[j],r))]+[t[k] for k in keep]
        assert all(sum(x[ii]*y[jj] for x,y in zip(m,u))==0 for ii in range(2) for jj in range(2))
        parts.append(br(t[i],t[j])/(h*r*r)*lower(m,u,order))
    if detail:return parts,zs
    return sum(parts)
def safe(l,t,o,lower,seed,detail=False):
    for k in range(100):
        try:return recursive(l,t,o,lower,seed+41*k,detail)
        except (ZeroDivisionError,ValueError):pass
    raise ValueError('no regular shift')
def main():
    rec=[];ratios=set()
    for seed in (127,234,553,862,718,1294):
        try:l,t=frame(5,seed)
        except (ZeroDivisionError,ValueError):continue
        vals=[]
        for o in range(3):
            a=safe(l,t,o,f4,49);b=safe(l,t,o,f4,313);assert a==b
            vals.append(str(f5(l,t,o)/a))
        ratios.add(tuple(vals));rec.append(dict(seed=seed,ratios=vals))
    print('five-point calibration',ratios,flush=True)
    out=[]
    for seed in (306,739,182,911,1201):
        try:l,t=frame(6,seed)
        except (ZeroDivisionError,ValueError):continue
        vals=[]
        for o in range(3):
            parts,zs=safe(l,t,o,f5,29,True);v=sum(parts)
            assert v==safe(l,t,o,f5,833)
            perm=(5,3,0,4,1,2)
            assert v==safe([l[k] for k in perm],[t[k] for k in perm],o,f5,18)
            # F(z)=sum_i partial_i/(1-z/z_i), which falls at least as z^-3 at w14.
            for j in range(1,3):assert not sum(x*z**j for x,z in zip(parts,zs))
            vals.append(str(v))
        out.append(dict(seed=seed,lambda_=l,tilde=t,stripped_sums_unit_splitting=vals))
    print('six-point exact reconstructed controls',len(out),flush=True)
    (ROOT/'six-mhv-reconstruction.json').write_text(json.dumps(dict(calibration=rec,examples=out),default=str,indent=1))
if __name__=='__main__':main()
