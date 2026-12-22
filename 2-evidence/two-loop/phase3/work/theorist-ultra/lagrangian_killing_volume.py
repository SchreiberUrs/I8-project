"""Test the ninth, horizontal bivector Killing charge on the two normalized strict trace matrices."""
from clebsch_killing_lift_rank import *
from clebsch_killing_algebra import spin
def test(chis,recoils=RHO):
    tar,oth=recoils;eta=tuple(x+y for x,y in zip(tar,oth))
    E=spinors(eta)+[spin(z) for z in chis];n=len(E);M=1<<n
    from clebsch_killing_volume import kernels,compress,slash,G
    kb,ks=hc.geom()[8:10]
    kt=tuple(a+b for a,b in zip(kb,ks))
    assert all(not G['bil'](a,slash(kt,b)) for a in E for b in E)
    K=E[-1];mu=G['bil'](K,slash(kb,K));nu=G['bil'](K,slash(ks,K))
    print('hard bilinear square values',mu,nu,flush=True)
    assert not kernels(compress([{(l,m):v for l,k in enumerate((kb,ks)) for m,v in slash(k,e).items()} for e in E],[]),n)
    heads=[];labels=[]
    signs=np.array([(-1)**sum((m>>i&1)*(not (m>>j&1)) for i in range(n) for j in range(i+1,n)) for m in range(M)],np.int64)
    swap=np.array([(-1)**((m.bit_count()%2)*((n-m.bit_count())%2)) for m in range(M)])
    for o in (0,1):
        kb,ks=hc.geom()[8+o],hc.geom()[9-o]
        A=[projected(actions(kb,(0,({},positive(o,cov(u),(0,0,0,0)))),E),o) for u in range(4)]
        for v in range(4):
            h,c=free(o,cov(v),cov(0),tar)
            h={(i,j):h.get(tuple(sorted((i,j))),0) for i in range(11) for j in range(11) if h.get(tuple(sorted((i,j))),0)}
            BB=projected(actions(ks,(0,(h,c)),E),1-o)[::-1]
            for u in range(4):
                heads.append(np.sum((signs*(swap if o else 1))[:,None]*A[u]*BB,axis=0)%P);labels.append((o,u,v))
    H=np.array(heads);I=np.array([((-2 if not o else -pow(128,-1,P)) if u==v else 0) for o,u,v in labels])
    print('new parameters',chis,'rank',rank(H)[0],'orientation ranks',rank(H[:16])[0],rank(H[16:])[0],'normalized signed trace nonzero tests',np.count_nonzero(I@H%P),'first',int((I@H%P)[0]),flush=True)
    if len(chis)==1 and chis[0]=={5:1,10:1}:
        transformed=np.vstack((H[:16],H[16:])).T
        _,p,red=rank(transformed)
        print('first pivot columns',p)
        for i in range(16):
            print('cross-relation',i,[(j,int(a)) for j,a in enumerate(red[:16,16+i]) if a])
        # Necessary tests for maintaining a prescribed total strict trace under free orientation redistribution.
        for sign in (1,-1):
            W=np.vstack((np.eye(16,dtype=np.int64),sign*256*np.eye(16,dtype=np.int64)))
            a=np.column_stack((H,W));target=np.r_[np.zeros(D,dtype=np.int64),np.eye(4,dtype=np.int64).ravel()][None,:]
            print('scaled unsigned stripped-trace sign',sign,'joint rank',rank(a)[0],'rank with target',rank(np.vstack((a,target)))[0])
    return H
if __name__=='__main__' and '--isotropic' in sys.argv:
    h=(-2,-3,4,2)
    a,b=RHO
    for oth in (h,tuple(x+y for x,y in zip(a,h))):
        print('symplectic recoil pair',a,oth,flush=True)
        test([{5:1,10:1}],(a,oth))
elif __name__=='__main__':
    test([{5:1,10:1}])
    if '--other' in sys.argv:
        for K in ({3:1,12:1},{9:1,6:1},{3:1},{12:1},{5:1},{9:1}):test([K])
