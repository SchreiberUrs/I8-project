"""Project the detector jets first and contract the full initialized and homogeneous contacts together."""
import B6_extended as ex
from A0010_totalcontact import allcols,weight4,operators,mats,const_gemm
from A0010_allpull import minors_by_degree,pull_degree
from time import perf_counter
import numpy as np
F=ex.F;P=ex.P
def blocks(j,i,th,fi,direct):
    L,R,rf,pre,s=ex.frame(j,i,4,th,ex.XI,ex.FLAGS[fi],direct)
    names=[str(r)+n+str(j-3) for r in (0,1) for n in ('psi','lowgrav' if j==3 else 'grav')]
    out=[[np.zeros((F.N,n),np.int64) for n in (1,100,441)] for _ in names]
    for b in range(5):
        terms=[ex.rows(name,b) for name in names]
        words=sorted({w for row in terms for w in row[0]});ind={k:h for h,k in enumerate(words)}
        if not words:continue
        X=minors_by_degree(j,i,rf,s,words,b);q=min(b,4-b)
        for ws,(w,pp,M) in zip(out,terms):
            if not w:continue
            xx=X[:,[ind[t] for t in w]]
            if np.any(xx):ws[q]=(ws[q]+pull_degree(xx,pp,M))%P
    tests=[];a4,M4=weight4();_,_,M6=operators()
    for n,ws in enumerate(out):
        mat=[ws[0][:,:,None],const_gemm(ws[1],M4.T)[:,a4],const_gemm(ws[2],M6.T)[:,mats]]
        k=(1+n%2,*F.shape_[1:]);tests.append((k,[F.mul(q,F.const(pre).v)%P for q in mat]))
    return L,R,tests
def evaluate(j,i,theta,fi,direct):
    t=perf_counter();L,R,tests=blocks(j,i,theta,fi,direct);t1=perf_counter()
    # Each target uses its full detector box, but the six-wave state can be
    # calculated in the componentwise maximum of its demanded powers.
    oldcoords=F.coords;idx={c:i for i,c in enumerate(oldcoords)}
    adjusted=[];allcaps=[]
    for k,qs in tests:
        nonzero=np.logical_or.reduce([np.any(q,axis=(1,2)) for q in qs])
        supp=[c for c,present in zip(oldcoords,nonzero) if present and all(x<=y for x,y in zip(c,k))]
        lower=tuple(min(c[i] for c in supp) for i in range(4)) if supp else k
        cap=tuple(y-x for x,y in zip(lower,k));allcaps.append(cap);adjusted.append((lower,cap,qs,bool(supp)))
    if not any(t[-1] for t in adjusted):return np.zeros((2,2,9),dtype=int).tolist(),[round(t1-t,3),0]
    shape=tuple(map(max,zip(*allcaps)));F.setring(shape);geo=[idx[c] for c in F.coords]
    def shrink(mat):
        return np.array([F.Q(z.v[geo]) if isinstance(z,F.Q) else z for z in mat.flat],dtype=object).reshape(mat.shape)
    L,R=shrink(L),shrink(R);tests=[]
    for lower,cap,qs,nonzero in adjusted:
        new=[np.zeros((F.N,*q.shape[1:]),dtype=np.int64) for q in qs]
        if nonzero:
            ii=[i for i,c in enumerate(F.coords) if all(x<=y for x,y in zip(c,cap))]
            jj=[idx[tuple(x+y for x,y in zip(F.coords[i],lower))] for i in ii]
            for small,big in zip(new,qs):small[ii]=big[jj]
        tests.append((cap,new))
    a=allcols(L,R,tests).reshape(2,2,9)
    return a.tolist(),[round(t1-t,3),round(perf_counter()-t1,3)]
if __name__=='__main__':
    import sys
    from B6_3111_lower import install
    install();j,i,th=map(int,sys.argv[1:4]);d=ex.af.shortlist(j,th,0)
    a,t=evaluate(j,i,th,0,d);print(a,t,flush=True)

