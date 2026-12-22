"""All-minimal four-origin slots, low sums and the four-high character bound."""
import os
os.environ['I8_TATE_LEGS']='large,large,large,large'
from B5_soft_four_grav import *
from collections import Counter
from itertools import permutations
def tens(cs):
    a=Counter({(0,0,0):1})
    for c in cs:
        z=Counter()
        for t,n in a.items():
            for v,p in c.items():z[add(t,v)]+=n*p
        a=z
    return a
def inv(c):
    rho=(5,3,1);out=0
    for p in permutations(range(3)):
        sg0=(-1)**sum(i>j for h,i in enumerate(p) for j in p[h+1:])
        for v in product((-1,1),repeat=3):
            u=tuple(rho[h]-v[h]*rho[p[h]] for h in range(3))
            out+=sg0*int(np.prod(v))*c[u]
    return out
def rows(mats):return [Counter(map(tuple,m)) for m in mats]
def gh(g):
    return Counter(tuple(W[list(v)].sum(axis=0)) if v else (0,0,0) for v in combinations_with_replacement(range(8),g))
def low():
    totals=[]
    for ks in (('large','zero','zero','zero'),('mid','small','zero','zero'),('small','small','small','zero')):
        A=inv(tens(rows([mod(k,0).weights for k in ks])+[gh(2)]));totals.append(A)
        print('K=3',ks,'middle scalar dimension',A,flush=True)
    assert totals==[0,0,1]
    q=diff('small',0);assert len(rr((q[0]+q[7])%P,P)[1])==7
def grav():
    pp=Phys(7);dims=[]
    for g in (0,1,2):
        dim0=sum(inv(tens(rows([leg('large',x,7).weights for x in d])+[gh(g)])) for d in pp.conf(g))
        dims.append(dim0)
    assert dims==[22,28,12];print('K=12 Weyl dimensions',dims,flush=True)
    for g,expected in [(0,19),(1,9)]:
        n,_=pp.base(g);D=pp.outgoing(g);r=n-kernel(D.values(),n).shape[1]
        assert n==dims[g] and r==expected
    print('K=12 exact H1 28-19-9=0',flush=True)
if __name__=='__main__':low();grav()

