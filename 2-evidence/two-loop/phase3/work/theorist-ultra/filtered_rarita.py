"""A three-step filtration of the covariant RS cut, with exact longitudinal blocks."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from hashlib import sha256
from pathlib import Path
import longitudinal_rarita as g
ct,s,r=g.ct,g.s,g.r
HERE=Path(__file__).resolve().parent
PIN="16e3483a94fd6bc964e16816612ebe053053a1053b3e5d03fa438cb6ad3e021f"


def prop(p,J): return s.add(*((Q(a,81),r.operate(J,lambda k:r.prop(i,k))) for i,a in enumerate(p) if a))
def trace(z): return s.add(*((a,dict(r.blade((j//32,),j%32))) for j,a in z.items()))


def ref(p):
    i=next(i for i in range(5) if p[i])
    return i,1/Q(p[i])


def gaugepart(z,p):
    i,c=ref(p)
    return {j%32:a*c for j,a in z.items() if j//32==i}


def section(p,rho):
    if not rho: return {}
    i,c=ref(p)
    return s.add((-Q(9,4),prop(p,{32*(5+i)+m:c*v for m,v in rho.items()})))


def split(z,p):
    rho=trace(z)
    free=s.add((1,z),(-1,section(p,rho)))
    eta=gaugepart(free,p)
    u=s.add((1,free),(-1,g.gauge(p,eta)))
    assert not trace(u) and not gaugepart(u,p)
    return eta,u,rho


def join(states,p):
    eta,u,rho=states
    return s.add((1,g.gauge(p,eta)),(1,u),(1,section(p,rho)))


def step(grades,z,F,L,R):
    left,right=grades
    if not z: return {}
    if right==0:
        assert left==0
        return s.add((Q(1,12),ct.gamma(g.column(L),ct.gamma(F,z))))
    if left==2:
        assert right==2
        return s.add((Q(1,12),ct.gamma(F,ct.gamma(g.column(R),z))))
    V=z if right==1 else section(R,z)
    out=s.spin(V,F,L)
    return split(out,L)[left]


def expanded(J,ps,fs):
    start=split(prop(ps[-1],J),ps[-1])
    sums=[defaultdict(Q) for _ in range(3)]; counts=[0]*3
    for seq in combinations_with_replacement((0,1,2),len(ps)):
        z=start[seq[-1]]
        for j in range(len(fs)-1,-1,-1):
            z=step(seq[j:j+2],z,fs[j],ps[j],ps[j+1])
            if not z: break
        for k,c in z.items(): sums[seq[0]][k]+=c
        if z: counts[seq[0]]+=1
    return tuple(r.clean(z) for z in sums),counts


def full(J,ps,fs):
    z=prop(ps[-1],J)
    for j in range(len(fs)-1,-1,-1): z=s.spin(z,fs[j],ps[j])
    return z


if __name__=="__main__":
    assert sha256((HERE/"longitudinal_rarita.py").read_bytes()).hexdigest()==PIN
    for t in (1,-1):
        ps,fs=g.waves(t)
        for j,F in enumerate(fs):
            L,R=ps[j:j+2]
            # Every covariant input column verifies the second diagonal Ward identity.
            for k in range(352):
                z=prop(R,{k:1})
                actual=trace(s.spin(z,F,L))
                assert actual==step((2,2),trace(z),F,L,R)
            for k in range(32):
                rhs=step((0,0),{k:1},F,L,R)
                assert s.spin(g.gauge(R,{k:1}),F,L)==g.gauge(L,rhs)
        J={32*vec+m:Q(((5*vec+7*m+2)%11)-5) for vec in range(11) for m in range(32)}
        out,counts=expanded(J,ps,fs)
        raw=full(J,ps,fs)
        assert join(out,ps[0])==raw
        assert out==split(raw,ps[0])
        print(t,"nonzero grade itineraries",counts,"three output supports",[len(z) for z in out],
              "raw output support",len(raw),flush=True)
