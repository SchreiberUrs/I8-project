"""Verbatim copies (auditor replay): adapted, states, open_at from the release's
work/second-night/mixed_checks.py; sg and U from night_two_plane_density.py;
det, unit, dot, add, scale from step8_checks.py (20261116T141606Z-seven-current.zip)."""
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
from step8_checks import det,unit,dot,add,scale
U=tuple(unit(5,i) for i in range(5))
sg=lambda m,n:(-1)**sum(bool(m&(1<<a)) and bool(n&(1<<b)) for a,b in combinations(range(4),2))

@lru_cache(40000)
def adapted(h):
    # For a generic quintic choose its four external momenta as the oriented
    # plane basis. For the cubic complete its two momenta in a four-plane.
    for boost in combinations(U,4-len(h)):
        four=h+boost
        for v in U:
            d=det((*four,v))
            if d:
                return four+(v,d)
    return None

@lru_cache(100000)
def states(f,h):
    n=tuple(det(f[:4]+(e,)) for e in U)
    u=f[4];d=f[5]
    out=[n]
    for mask in range(1,16):
        k=mask.bit_length()-1;t=f[k];a=out[mask^(1<<k)]
        if not any(a) or mask==15:
            v=(0,)*5
        elif mask.bit_count()%2:
            v=add(scale(t,dot(u,a)),scale(u,-dot(t,a)))
        else:
            v=tuple(det((h,u,t,a,e)) for e in U)
        out.append(v)
    return out

def open_at(ids,h,p,vec,first):
    pass
    side=tuple(h[i] for i in ids)
    f=adapted(side)
    if f is None:return (0,)*5
    z={0:1}
    for j in ids:
        ss=states(f,h[j]); dd={}
        for k,s in enumerate(ss):
            if k.bit_count()%2!=(j in vec):continue
            value=dot(s,p[j])
            if not value:continue
            for m,t in z.items():
                if not m&k:dd[m|k]=dd.get(m|k,0)+t*value*sg(m,k)
        z=dd
    inner=states(f,scale(add(*side),-1))
    return tuple(F(sum(t*(sg(15^m,m) if first else sg(m,15^m))*inner[15^m][j] for m,t in z.items()),f[5]**4) for j in range(5))

