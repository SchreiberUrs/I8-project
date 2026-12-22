"""Compare the repeated polarized split minors to literal fourteen-column minors on the same graph."""
from collections import defaultdict
import sys,random
import numpy as np
import B5_fourspan_cluster_five as C
import B5_fourspan_mixed_jet as J
M,L,F,P=C.M,C.L,C.F,C.P
from B5_fourspan_angular_jet_fixed import tab
from functools import cache
class Raw:
    def __init__(self,N):
        self.seeds=tuple(range(89801,89801+N))
    @cache
    def vals(self,rows,seq):
        ix,s=J.A.index(seq)
        return J.table(rows,self.seeds)[0][ix]*s[:,None]%P
    def row(self,c,key):
        base=(0,1,13,12)
        rows=[base+tuple((2+i if i<3 else 6+i) for i in range(6) if k>>i&1) for k in key]
        rows += [base if v[0] else (-1,) for v in c[0][len(key):]]
        ext=1
        for e in c[2]:ext=-ext*self.vals(base,tuple(2*k+s for k in sorted(e) for s in (0,1)))%P
        a=np.zeros(len(self.seeds),np.int64)
        for word,k in J.input_terms(c):
            x=ext
            for rs,seq in zip(rows,word):x=x*self.vals(rs,seq)%P
            a+=k*x.sum(axis=0)
        return a%P
def run(s,N=2):
    nu=tuple(map(int,s));rng=random.Random(86912);R=Raw(N)
    pool=[]
    for w in C.C.weights([nu]):
        if sum(w)%4:continue
        for _,v in L.module(nu,w):pool+=list(v)
    sel=sorted(set(pool));rng.shuffle(sel);sel=sel[:45]
    ev=C.Eval(nu,[[{k:1}] for k in sel],N,M.tables(N));count=0
    for i in range(35):
        eps=rng.choice(list(C.C.product((1,-1),repeat=3)));c=F.candidate(nu,eps,rng)
        if c is None or c[1]>8:continue
        z=ev.evaluate(c).reshape(len(sel),N)
        for j,k in enumerate(sel):
            q=R.row(c,k)
            if not np.array_equal(q,z[j]):
                print('FAIL',s,i,k,c,q,z[j],flush=True);return
            count+=int(np.any(q))
    print(s,'nonzero raw comparisons',count,'passed',flush=True)
if __name__=='__main__':run(sys.argv[1])
