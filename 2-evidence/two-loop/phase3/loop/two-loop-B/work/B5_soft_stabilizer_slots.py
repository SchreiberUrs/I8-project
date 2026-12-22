"""Spin(7)-scalar hypercohomology slots for top longitudinal intrinsic soft sectors."""
from B5_soft_stabilizer_ce import character
from B5_mixed_soft_plane import coefficient
from collections import Counter
def slots(m,s,N,h,ex=1,weight=20):
    """Return positive hard-normal slots grouped by orbital degree and hook."""
    assert N>0
    out={}
    for i,weights in enumerate(character(s,ex if s==2 else 0)):
        g=h-i
        a=4+3*m+2*N-3*g+6*s-2*weight
        if a%3:continue
        p=a//3
        if not 0<=p<N:continue
        for w,k in weights.items():
            twice=tuple(2*x-g+m+p for x in w)
            if any(x<0 or x%2 for x in twice):continue
            lam=tuple(x//2 for x in twice)
            if sum(lam)!=N:continue
            lam=tuple(x for x in lam if x)
            for nu,v in coefficient(N,p,lam,m).items():
                row=out.setdefault((i,p,lam),Counter());row[nu]+=v*k
    return out
if __name__=='__main__':
    for m,s,N,gs in [(2,2,3,(0,1,2)),(1,2,3,(-1,0,1)),(3,2,3,(1,2,3)),(3,1,6,(0,1,2))]:
        for h in gs:print((m,s,N,h),slots(m,s,N,h),flush=True)


