"""Rational ranks needed for good reduction of the middle-origin restriction test."""
from B5_soft_mixed_exact import *
size['extra']=2
from B5_soft_clifford_modules import packed,vops
def extra():
    for d in range(5):
        m=mod('extra',d);A,delta,_=extops(2-d);F,D,_=extops(4-d)
        ar=packed([np.array([np.kron(y,eye(A.shape[1]))+np.kron(eye(7),x) for x,y in zip(A,vops)]),F])
        assert all(np.array_equal(v@m.C,m.C@centered(a)) for v,a in zip(ar,m.A))
        if d<4:
            n=mod('extra',d+1);de=packed([np.array([np.kron(eye(7),x) for x in delta]),D])
            assert all(np.array_equal(v@m.C,n.C@centered(a)) for v,a in zip(de,diff('extra',d)))
def run():
    ks=('large','large','small','mid')
    n,A=Exact(ks,7).measure([7]);print('3321 source exact scalar/outgoing',n,A.rank(),flush=True)
    extra();n,B=Exact(ks[:-1]+('extra',),7,True).measure(range(8));print('3321 localized exact scalar/dual top',n,B.rank(),flush=True)
    assert A.rank()==46 and B.rank()==11
if __name__=='__main__':run()

