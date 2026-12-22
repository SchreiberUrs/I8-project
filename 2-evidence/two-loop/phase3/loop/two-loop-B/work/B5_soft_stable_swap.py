"""Move a Tate shift through two identical legs via an exterior Hopf shear."""
from B5_soft_mixed_shift import *
from B5_soft_clifford_modules import B,masks,sg
from itertools import combinations
@cache
def hodge(d):
    mm=masks(8,d);dual={t:i for i,t in enumerate(masks(8,8-d))}
    T=np.zeros((len(dual),len(mm)),np.int64)
    for j,m in enumerate(mm):T[dual[255^m],j]=(-1)**(d*(d+3)//2)*sg(m,255^m)
    return T
@cache
def metric(d):
    mm=masks(8,d);ix={t:i for i,t in enumerate(mm)};F=np.zeros((len(mm),len(mm)),np.int64)
    for j,m in enumerate(mm):
        u=0;s=1
        for i in range(8):
            if m&(1<<i):
                k=7^i;s*=int(B[k,i])*sg(u,1<<k);u|=1<<k
        F[ix[u],j]=s
    assert np.array_equal(F@F,eye(len(F)));return F
@cache
def split(k,d):
    start=8-2*size[k];n=len(masks(8,d))
    if d<start:return np.zeros((0,n),np.int64),np.zeros((n,0),np.int64),eye(n)
    m=mod(k,d-start);proj=m.C.T@hodge(d)%P;comp=metric(d)@proj.T%P
    sec=comp@inv(proj@comp%P)%P
    assert np.array_equal(proj@sec%P,eye(len(proj)))
    return proj,sec,(eye(n)-sec@proj)%P
def subm(m):
    t=m
    while True:
        yield t
        if not t:break
        t=(t-1)&m
@cache
def shear_indices(d,e,minus):
    out={}
    for i,m in enumerate(masks(8,d)):
        for j,n in enumerate(masks(8,e)):
            for t in subm(n&~m):
                u=t.bit_count();a=d+u;b=e-u
                ids=out.setdefault((a,b),[[],[],[]]);r=masks(8,a).index(m|t)*len(masks(8,b))+masks(8,b).index(n^t)
                s=sg(m,t)*sg(t,n^t)*((-1)**u if minus else 1)
                ids[0].append(r);ids[1].append(i*len(masks(8,e))+j);ids[2].append(s)
    return {k:[np.array(x,np.int32) for x in v] for k,v in out.items()}
def shear(z,minus):
    out={}
    for (d,e),x in z.items():
        for (a,b),(r,c,v) in shear_indices(d,e,minus).items():
            key=(a,b);y=out.setdefault(key,np.zeros((len(masks(8,a))*len(masks(8,b)),x.shape[-1]),np.int64))
            np.add.at(y,r,v[:,None]*x[c])
    return {k:v%P for k,v in out.items()}
@cache
def local(k,d,jq):
    """Coefficient matrices for exchange on I_d tensor Q_jq; masks are contractions."""
    e=8-2*size[k]+jq
    m=slot(k,d,False,7);C=m.C;proj,sec,_=split(k,e)
    n=C.shape[1]*len(proj)
    key=(d,e);out={}
    # Chunk the multiplicity columns to keep both exterior shears small.
    for j in range(0,n,40):
        ix=np.arange(j,min(n,j+40));x=(C[:,ix//len(proj)][:,None,:]*sec[:,ix%len(proj)][None,:,:])%P
        z=shear({key:x.reshape(-1,len(ix))},False)
        for (a,b),y in z.items():
            V=split(k,b)[2];v=y.reshape(len(masks(8,a)),len(V),-1)
            z[a,b]=(V@v%P).reshape(-1,len(ix))
        z=shear(z,True)
        for (a,b),y in z.items():
            jq2=a-(8-2*size[k])
            if jq2<0 or b>8-2*size[k]:continue
            target=slot(k,b,False,7);Q=split(k,a)[0]
            v=np.einsum('ai,ijL->ajL',Q,y.reshape(len(masks(8,a)),len(masks(8,b)),-1))%P
            v=v.transpose(1,0,2).reshape(len(masks(8,b)),-1)
            v=target.extract(v).reshape(len(target.weights)*len(Q),len(ix))
            A=out.setdefault((b,jq2),np.zeros((len(v),n),np.int64))
            A[:,ix]=((-1)**(a*b)*v)%P
    return {d:v for d,v in out.items() if np.any(v)}
def test(k='mid'):
    for d in range(9):
        p,_,_=split(k,d)
        if d<=8-2*size[k]:assert not np.any(p@slot(k,d,False,7).C%P)
        if d>8-2*size[k]:
            ds=d-(8-2*size[k]);q=mapslot(k,ds,True,7)
            assert all(np.array_equal(split(k,d-1)[0]@z%P,r@p%P) for z,r in zip(extops(d)[1],q))
    for d,e in [(1,1),(2,3)]:
        z=np.arange(len(masks(8,d))*len(masks(8,e)),dtype=np.int64)[:,None]%P
        q=shear(shear({(d,e):z},False),True)
        assert np.array_equal(q[d,e],z) and all(not np.any(v) for k,v in q.items() if k!=(d,e))
    print('verified quotient, signs, opposite Hopf shears')
if __name__=='__main__':test()

