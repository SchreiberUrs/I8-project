"""Exact hard-pair contour-crossing check for the low positive graviton
and all three high negative gravitons. Only the three original hard-pair
masses have moving poles in the low dotted scale at the origin.
"""
from A0010_sew import *
from A0010_angular import four
def br(a,b):return a[0]*b[1]-a[1]*b[0]
def trial(j,k,s):
    ell=[(1,2),(4,-1),(2,1),(-1,3)];rr=[(2,-3),(3,1),(-1,2),(1,3)]
    hs=[2*s,3*s,5*s]
    def legs(z):
        ss=hs+[z];a=(1,0)
        hard=[tuple(a[d]-sum(t*r[i]*l[d] for t,l,r in zip(ss,ell,rr)) for d in range(2)) for i in (0,1)]+[a]
        return hard+ell,[(1,0),(0,1),(-1,-1)]+[tuple(t*x for x in r) for r,t in zip(rr,ss)]
    def mass(z):
        l,t=legs(z);return -br(l[j],l[k])*br(t[j],t[k])
    mm=mass(0);v=mass(1)-mm;assert mass(2)==mm+2*v and v
    z=-F(mm)/v;l,t=legs(z);assert not mass(z) and z
    B=[four(a,b) for a,b in zip(l,t)];gs,L,keep,gamma=align(B,j,k)
    # On <jk>=0 the fused six-wave branch still has two positives incl. low.
    # Use the component of a six-wave anti-MHV vertex fixed by square delta^16.
    neg=(2,3,4,5);I=np.eye(14,dtype=int).astype(object)
    Y=np.array([I[2*i+(i in neg)] for i in range(7)],dtype=object)
    h,X=fused(Y,j,k,gs,keep)
    # Quotienting by z^8 can be implemented by setting the low dotted spinor
    # to its unscaled value inside its bracket. All other factors are units
    # or polynomials (and no high-scale inverse occurs).
    fused_positive=(j,k)==(0,1);posdot=L[2:,1] if fused_positive else t[next(i for i in (0,1) if i not in (j,k))]
    l6=[tuple(L[:2,2*i]) for i in range(6)];pol=M.bases(l6)
    pref=-gamma**2*h**4/v*br(rr[3],posdot)**8
    expected=[pref*F(z)**4*b for b in pol]
    val=central(L,X)
    got=[-gamma**2*h**4*val[n]/(v*z**4) for n in (1,2)]
    assert got==[-12*expected[1],12*(expected[1]-expected[0])],(got,expected)
    assert all(g==(-gamma**2*h**4/v)*br(t[-1],posdot)**8*f/z**4 for g,f in zip(expected,pol))
    return dict(pair=[j,k],scale=str(s),root=str(z),polarizations=[str(p) for p in expected])
if __name__=='__main__':
    controls()
    print(json.dumps(dict(vanishing_multisoft_order_at_least=4,tests=[trial(i,j,F(s)) for i,j in combinations(range(3),2) for s in (2,3)]),indent=2))
