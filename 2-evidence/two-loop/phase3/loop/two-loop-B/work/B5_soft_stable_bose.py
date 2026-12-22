"""S3 action on the actual 3222 quotient with a moving Tate shift."""
from B5_soft_stable_swap import *
from pathlib import Path
K0=('large','mid','mid','mid')
receipt=Path(__file__).with_name('B5-soft-3222-dual-top.npz')
def setup(dual):
    m=Mixed(K0,7,dual);sl={};hs={};n=0
    for d in m.ds(m.degree):
        h=m.H(d)
        if h.shape[1]:hs[d]=h;sl[d]=slice(n,n+h.shape[1]);n+=h.shape[1]
    return m,sl,hs,n
def null(m,sl,H,n,ops):
    X={d:np.pad(h,((0,0),(sl[d].start,n-sl[d].stop))) for d,h in H.items()}
    a=(0,0,0)
    for o in ops:X=m.cheb(a,X,o);a=add(a,W[o])
    return kernel(X.values(),n)
def save():
    m,sl,H,n=setup(True);Y=null(m,sl,H,n,range(8));assert Y.shape==(72,57)
    np.savez(receipt,kernel=Y);print('saved exact-size dual-top kernel modulo',P,flush=True)
def swaps(m,sl,H,n):
    Ta=np.zeros((n,n),np.int64);Tb=np.zeros((n,n),np.int64)
    for d,h in H.items():
        src,_=m.indices(d,(0,0,0))
        e=(d[0],d[2],d[1],d[3]);tar,ix=m.indices(e,(0,0,0))
        z=np.zeros_like(h);z[[ix[tuple(t[j] for j in (0,2,1,3))] for t in src]]=(-1)**(d[1]*d[2])*h%P
        Ta[sl[e],sl[d]]=msolve(H[e],z)
        pairdim=len(m.module(d,3).weights);jm=src[:,2]*pairdim+src[:,3]
        for (b,q),A in local('mid',d[2],d[3]).items():
            e=(d[0],d[1],b,q);tar,ix=m.indices(e,(0,0,0));v=np.zeros((len(tar),len(h.T)),np.int64)
            nq=len(m.module(e,3).weights)
            for j in np.unique(jm):
                ids=np.flatnonzero(jm==j)
                for u in np.flatnonzero(A[:,j]):
                    idx=[ix[a,b0,u//nq,u%nq] for a,b0 in src[ids,:2]]
                    v[idx]+=int(A[u,j])*h[ids]
            v%=P
            if np.any(v):Tb[sl[e],sl[d]]=msolve(H[e],v)
    return Ta,Tb
def main():
    m,sl,H,n=setup(False);X=null(m,sl,H,n,[7])
    t,ts,TH,nn=setup(True);C=np.zeros((n,n),np.int64)
    for d,h in H.items():
        a,_=m.indices(d,(0,0,0));b,ix=t.indices(d,(0,0,0))
        C[ts[d],sl[d]]=TH[d][[ix[tuple(v)] for v in a]].T@h%P
    assert len(rr(C,P)[1])==72
    Y=np.load(receipt)['kernel'];R=Y.T@C%P;Q=R@X%P;_,js,rs=rr(Q,P)
    assert len(js)==3;read=R[rs];V=X[:,js];inv0=inv(read@V%P)
    if "--cached" in __import__("sys").argv:
        data=np.load(receipt.with_name("B5-soft-3222-swap.npz"));T,U=data["T"],data["U"]
    else:T,U=swaps(m,sl,H,n)
    a=inv0@read%P@T%P@V%P;b=inv0@read%P@U%P@V%P
    for J,raw in [(a,T),(b,U)]:
        assert np.array_equal(J@J%P,eye(3))
        assert np.array_equal(J@inv0%P@read%P@X%P,inv0@read%P@raw%P@X%P)
    assert np.array_equal(a@b%P@a%P,b@a%P@b%P)
    traces=[(int(np.trace(v))+P//2)%P-P//2 for v in (a,b,a@b%P)]
    tt,_,c=traces;mul=[(3+3*tt+2*c)//6,(3-3*tt+2*c)//6,(3-c)//3]
    print('S3 two transposition traces, three-cycle',traces,'triv,sign,std',mul,flush=True)
if __name__=='__main__':
    import sys
    if '--generate' in sys.argv:save()
    else:main()


