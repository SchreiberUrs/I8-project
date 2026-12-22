"""Exchange of two unshifted identical factors in the singly shifted Tate calculation."""
from B5_soft_mixed_shift import *
def run(ks,pair):
    i,j=pair;result=[]
    for dual,ops in [(False,[7]),(True,range(8))]:
        m=Mixed(ks,7,dual);sl={};hs={};n=0
        for d in m.ds(m.degree):
            h=m.H(d)
            if h.shape[1]:hs[d]=h;sl[d]=slice(n,n+h.shape[1]);n+=h.shape[1]
        T=np.zeros((n,n),np.int64)
        for d,h in hs.items():
            e=list(d);e[i],e[j]=e[j],e[i];e=tuple(e);src,_=m.indices(d,(0,0,0));_,ix=m.indices(e,(0,0,0))
            ids=src.copy();ids[:,i],ids[:,j]=src[:,j],src[:,i]
            sgn=(-1)**(d[i]*d[j]+(d[i]+d[j])*sum(d[i+1:j]))
            y=np.zeros_like(h);y[[ix[tuple(t)] for t in ids]]=sgn*h%P
            T[sl[e],sl[d]]=msolve(hs[e],y)
        assert not np.any((T@T-eye(n))%P)
        X={d:np.pad(h,((0,0),(sl[d].start,n-sl[d].stop))) for d,h in hs.items()}
        a=(0,0,0)
        for o in ops:X=m.cheb(a,X,o);a=add(a,W[o])
        K0=kernel(X.values(),n);row=[]
        for sg0 in (1,-1):
            A=(eye(n)+sg0*T)%P
            dim0=len(rr(A,P)[1]);ker0=len(rr(A@K0%P,P)[1])
            row.append((dim0,dim0-ker0))
        result.append(row);print('dual',dual,'eigenspaces and map ranks',row,flush=True)
    hz=[result[0][i][0]-result[0][i][1]-result[1][i][1] for i in (0,1)]
    assert sum(hz)==3
    print(ks,'symmetric/alternating H',hz,flush=True)
if __name__=='__main__':
    import sys
    if sys.argv[1:]==['3321']:run(('large','large','mid','small'),(0,1))
    else:run(('large','mid','mid','mid'),(1,2))

