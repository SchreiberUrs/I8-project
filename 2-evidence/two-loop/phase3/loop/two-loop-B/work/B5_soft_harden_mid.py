"""Transport the 3321 and 3222 minimum through hardening one middle origin."""
from B5_soft_mixed_shift import *
from B5_soft_mixed_character import tens,inv as invchar
from collections import Counter
size['extra']=2
def prep(ks,dual,ops):
    m=Mixed(ks,7,dual);H={};sl={};n=0
    for d in m.ds(m.degree):
        h=m.H(d)
        ww=invchar(tens([Counter(map(tuple,m.module(d,i).weights)) for i in range(4)]))
        assert ww==len(h.T)
        if ww:H[d]=h;sl[d]=slice(n,n+ww);n+=ww
    X={d:np.pad(h,((0,0),(sl[d].start,n-sl[d].stop))) for d,h in H.items()};a=(0,0,0)
    for o in ops:X=m.cheb(a,X,o);a=add(a,W[o])
    z=kernel(X.values(),n);print('type',ks,'dual',dual,'slots',n,'rank',n-len(z.T),flush=True)
    return m,H,sl,z
def run(ks):
    m,H,sl,X=prep(ks,False,[7]);new=ks[:-1]+('extra',)
    t,J,ss,Y=prep(new,True,range(8))
    read=np.zeros((len(Y),len(X)),np.int64)
    for d,h in H.items():
        a,b=mod('extra',d[3]),mod('mid',d[3]);F=b.extract(a.C[-len(b.C):]).T
        assert np.array_equal(b.C@((F.T+P//2)%P-P//2),a.C[-len(b.C):])
        src,_=m.indices(d,(0,0,0));tar,ix=t.indices(d,(0,0,0))
        v=np.zeros((len(tar),len(h.T)),np.int64)
        for j in np.unique(src[:,-1]):
            ci=np.flatnonzero(src[:,-1]==j)
            for k in np.flatnonzero(F[:,j]):
                dst=[ix[r,s,u,k] for r,s,u in src[ci,:3]]
                v[dst]+=F[k,j]*h[ci]
        read[ss[d],sl[d]]=J[d].T@(v%P)%P
    C=Y.T@read%P@X%P
    _,cs,rs=rr(C,P)
    print('localized pairing rank',len(cs),'det',int(nmod_mat(C[np.ix_(rs,cs)].tolist(),P).det()),flush=True)
if __name__=='__main__':
    import sys
    run(('large','large','small','mid') if sys.argv[1:]==['3321'] else ('large','mid','mid','mid'))

