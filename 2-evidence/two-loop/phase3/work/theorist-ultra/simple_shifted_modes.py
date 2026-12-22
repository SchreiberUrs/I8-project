"""Four fixed scalar frequencies and an exponential-shifted copy with no F-squared modes."""
import affine_clebsch_minority as calc
from clebsch_jet_probe import np,inds,pairs,sgn,dual
from itertools import product
import sys
K0=np.eye(4,dtype=np.int64)
def data(j,kind):
    rng=np.random.default_rng(712841+73*j);amp=rng.integers(1,7,4)
    u=np.asarray((1,-1,2,-2)) if 'fixu' in kind else rng.integers(-3,4,4)
    v=np.asarray((2,1,-1,3)) if 'fixv' in kind else rng.integers(-2,3,4)
    return amp,u,v
def make(n,first,kind,K):
    S=[data(j,kind) for j in range(first,first+n)]
    amp,u,v=(np.stack(t) for t in zip(*S));h=np.broadcast_to(K0,(n,4,4))
    def tensor(ks,rep):
        deriv={I:np.sum(np.prod(ks[:,:,list(I)],axis=2)*amp,axis=1) for d in range(1,8) for I in inds(d)}
        out=[]
        for d in range(7):
            z=np.zeros((n,len(inds(d)),6),np.int64)
            for j,I in enumerate(inds(d)):
                for l,(a,b) in enumerate(pairs):
                    ia=tuple(sorted(I+(a,)));ib=tuple(sorted(I+(b,)))
                    z[:,j,dual[l]]=int(sgn[l])*(deriv[ia]*rep[:,b]-deriv[ib]*rep[:,a])
            out.append(z)
        return out
    A=tensor(h,u);B=tensor(h+v[:,None,:],v)
    return [np.stack([a,b]+[np.zeros_like(a)]*(K-1)) for a,b in zip(A,B)]
if __name__=='__main__':
    calc.make=make;calc.run(int(sys.argv[1]),'shift4-'+sys.argv[2],3,'--save' in sys.argv)

