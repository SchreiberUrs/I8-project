"""Separate the first nonzero multidegrees on the four-soft part of the candidate line."""
import numpy as np
from B5_soft_line_orders import eval0,interpolation,A,P
def run(s=4,aux=(0,1),seed=14729):
    h=7-s;r=np.zeros((4,7),np.int64);r[:,:h]=A.frames(h,4,1,seed)[0]
    for n,i in enumerate(aux):
        r[3-n]=0;r[3-n,h+i]=1;r[3-n,h-1]=-1
    rng=np.random.default_rng(seed);dirs=rng.integers(0,P,(2,s))
    mi=[1 if j in aux else 2 for j in range(s)]
    def coeff(scale):
        ray=np.zeros_like(r);ray[:2,h:]=dirs*np.array(scale)%P;ray[:2,h-1]=-ray[:2,h:].sum(axis=1)
        return int(interpolation()[sum(mi)+1]@eval0([(r+t*ray)%P for t in range(17)])%P)
    v=coeff([1]*s);out=[]
    for i in range(s):
        scale=[1]*s;scale[i]=2
        out.append((coeff(scale)*pow(2,-mi[i],P)-v)%P)
    print('aux',aux,'first jets at one extra on each leg',out,'total',v)
    assert sum(out)%P==v
if __name__=='__main__':
    for seed in range(14729,14733):run(seed=seed)
