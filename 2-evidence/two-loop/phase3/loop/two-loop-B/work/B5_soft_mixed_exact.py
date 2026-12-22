"""Exact ranks in the singly shifted four-origin scalar complexes."""
import os
os.environ.setdefault('I8_TATE_PRIME','1000003')
from B5_soft_mixed_shift import *
from B5_soft_tate_rational import centered,lift
from flint import fmpz_mat
def bounded(x):return int(np.abs(x).max(initial=0))
def check_legs(m):
    for i,k in enumerate(m.ks):
        q=i==3
        for d in range(m.cap[i]+1):
            y=slot(k,d,q,7)
            if q:
                z=mod(k,d);gen,_,_=extops(2*size[k]-d)
                for o,a in y.A.items():assert np.array_equal(z.C@(-centered(a).T),gen[o]@z.C)
                if d:
                    t=mod(k,d-1)
                    for a,b in zip(mapslot(k,d,q,7),t.rawD):assert np.array_equal(z.C@centered(a).T,b@t.C)
            else:
                C=centered(y.C);gen,de,_=extops(d)
                t0=10-2*size[k]-d
                if t0==2:
                    miss=mod(k,0).C
                    ids={v:j for j,v in enumerate(masks(8,8-d))}
                    eq=np.array([sg(j,255^j)*miss[ids[255^j]] for j in masks(8,d)]).T
                    assert not np.any(eq@C) and C.shape[1]+miss.shape[1]==len(C)
                for o,a in y.A.items():assert np.array_equal(C@centered(a),gen[o]@C)
                if d:
                    low=centered(slot(k,d-1,q,7).C)
                    for a,b in zip(mapslot(k,d,q,7),de):assert np.array_equal(low@centered(a),b@C)
class Exact(Mixed):
    def start(self):
        n=0;H={};slices={}
        for d in self.ds(self.degree):
            h=lift(self.H(d));n0=h.shape[1]
            if not n0:continue
            for o in self.roots:
                z=np.zeros((len(self.indices(d,roots[o])[0]),n0),np.int64)
                for i in range(4):
                    _,_,(r,c,v)=self.link(d,(0,0,0),o,i)
                    np.add.at(z,r,centered(v.astype(np.int64))[:,None]*h[c])
                assert not np.any(z),(d,o)
            H[d]=h;slices[d]=slice(n,n+n0);n+=n0
        X={}
        for d,h in H.items():
            x=np.zeros((len(h),n),np.int64);x[:,slices[d]]=h;X[d]=x
        return n,X
    def apply(self,a,states,o):
        out={};bound=0
        for d,x in states.items():
            if not np.any(x):continue
            for i in range(4):
                z=self.link(d,a,o,i,True)
                if z is None:continue
                e,n,(r,c,v)=z
                if not len(r):continue
                v=centered(v.astype(np.int64));bound+=bounded(v)*bounded(x)*int(np.bincount(r).max())
                assert bound<2**62
                if e not in out:out[e]=np.zeros((n,x.shape[1]),np.int64)
                np.add.at(out[e],r,v[:,None]*x[c])
        return out
    def measure(self,ops):
        n,X=self.start();a=(0,0,0)
        for o in ops:
            X=self.apply(a,X,o);a=add(a,W[o])
        G=fmpz_mat(n,n)
        for x in X.values():
            # Positive Gram accumulation, bounded at each integer block.
            for y in np.array_split(x,max(1,len(x)//2048)):
                if len(y)*bounded(y)**2<2**62:G+=fmpz_mat((y.T@y).tolist())
                else:
                    z=fmpz_mat(y.tolist());G+=z.transpose()*z
        return n,G
def run(ks):
    m=Exact(ks,7);check_legs(m);n,A=m.measure([7]);print('label',ks,'middle',n,'out',A.rank(),flush=True)
    del m
    t=Exact(ks,7,True);nn,B=t.measure(range(8));assert n==nn
    print('label',ks,'top',B.rank(),'H',n-A.rank()-B.rank(),flush=True)
if __name__=='__main__':
    import sys
    ks=('large','large','mid','small') if sys.argv[1:] == ['3321'] else ('large','mid','mid','mid')
    run(ks)

