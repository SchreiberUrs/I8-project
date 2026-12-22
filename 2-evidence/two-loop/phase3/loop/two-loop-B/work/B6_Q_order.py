"""Exact rational ordered-jet geometry on the simultaneous analytic lower ideal."""
import B6_ratjet as J
from B6_ratjet import R,np,fmpq
import A0010_modcut as cut
from A0010_ordered import layout,cumul
from contextlib import contextmanager
from itertools import product
@contextmanager
def ring(j,order0):
    order=[k for k in order0 if k!=j];local=[k for k in range(3,7) if k!=j]
    perm=[0]+[1+local.index(k) for k in order];inv=[perm.index(k) for k in range(4)]
    save=(R.coords,R.pairs,J.setring,cut.F,R.D);meta={}
    def setring(shape):
        box=tuple(shape[k] for k in perm);caps=tuple(x+y for x,y in zip(cumul(box),(0,0,2,4)))
        cc,a,b,ptr=layout(caps);coords=tuple(tuple(e[k] for k in inv) for e in cc)
        ss=np.r_[ptr,len(a)];pairs=tuple(tuple(zip(map(int,a[l:r]),map(int,b[l:r]))) for l,r in zip(ss,ss[1:]))
        R.D=J.shape_=tuple(max(e[k] for e in coords) for k in range(4))
        J.coords=coords;J.dots=pairs;J.N=len(cc);J.unit=np.zeros(J.N,dtype=object);J.unit[0]=1
        R.coords=lambda _:coords;R.pairs=lambda _:pairs
        meta.update(box=box,caps=caps,exponents=[cumul(c) for c in cc])
    J.setring=setring;cut.F=J
    try:yield meta
    finally:R.coords,R.pairs,J.setring,cut.F,R.D=save
def quotient(num,mass,alpha,meta):
    es=meta['exponents'];dd=mass.v
    supp=[e for e,v in zip(es,dd) if v];d=tuple(map(min,zip(*supp)))
    lookup={e:i for i,e in enumerate(es)};h=dd[lookup[d]];assert h
    cap=tuple(x+y for x,y in zip(cumul(alpha),d))
    assert all(x+y<=z for x,y,z in zip(cap,d,meta['caps']))
    if not any(v for e,v in zip(es,num) if all(x<=y for x,y in zip(e,cap))):return fmpq(0)
    n={e:fmpq(v) for e,v in zip(es,num) if v and all(x<=y for x,y in zip(e,cap))}
    shifts=[(tuple(x-y for x,y in zip(e,d)),v) for e,v in zip(es,dd) if v and e!=d and all(x-y<=z for x,y,z in zip(e,d,cap))]
    for e in product(*(range(x+1) for x in cap)):
        z=n.get(e,0)
        for a,v in shifts:
            if all(x<=y for x,y in zip(a,e)):z-=v*n.get(tuple(y-x for x,y in zip(a,e)),0)
        if z:n[e]=fmpq(z)/h
        elif e in n:del n[e]
    return n.get(cap,fmpq(0))
