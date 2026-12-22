"""Multisoft Taylor orders of the candidate line at random integral-liftable conserved flags."""
from itertools import combinations
import numpy as np
from B5_merge_certificate import A,P
from geometric_trace_map import rr
edges=[(0,3),(1,4),(1,6),(2,4),(3,5),(3,6),(5,6)]
pat=(0,[A.p2.index(e) for e in edges])
def eval0(z):
    x,y=A.tabs(z);return A.word(*pat,x,y)
def interpolation(n=16):
    v=np.array([[pow(j,i,P) for i in range(n+1)] for j in range(n+1)],np.int64)
    a,cs,_=rr(np.column_stack((v,np.eye(n+1,dtype=np.int64))),P)
    return a[:,n+1:]
def flags(s,js,seed,swap=None):
    rng=np.random.default_rng(seed);h=7-s
    k=A.frames(h,4,1,seed)[0]
    r=np.zeros((4,7),np.int64);r[:,:h]=k
    for n,i in enumerate(js):
        r[3-n,:]=0;r[3-n,h+i]=1;r[3-n,h-1]=-1
    dirs=rng.integers(0,P,(2,s))
    if swap is not None:dirs=dirs[:,swap]
    ray=np.zeros_like(r);ray[:2,h:]=dirs;ray[:2,h-1]=-dirs.sum(axis=1)
    mats=[(r+t*ray)%P for t in range(17)]
    return interpolation()@eval0(mats)%P
def main():
    for s in (1,2,3,4):
        for j in range(3):
            if j>s or 2-j>4-s:continue
            jets=[flags(s,tuple(range(j)),k) for k in range(14729,14737)]
            summed=np.any(jets,axis=0)
            print('soft legs',s,'soft auxiliaries',j,'minimum',2*s-j,'nonzero orders',np.flatnonzero(summed).tolist(),flush=True)
if __name__=='__main__':main()
