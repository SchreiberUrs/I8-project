"""First-normal spin conditions on mixed residual weights, with lower labels eliminated."""
from functools import cache
from itertools import product
from collections import Counter,defaultdict
import numpy as np
import sys
import B5_fourspan_cluster as C
import B5_fourspan_angular_jet_fixed as D
M=C.M;F=M.F;L=M.L;P=M.P;A=D.A
def fforms(nu):
    orig=L.E.higher
    L.E.higher=lambda z:orig(orig(z))
    try:
        ws=[w for w in product(range(-4,5),repeat=3) if w[0]>=w[1]>=w[2] and sum(w)%4==2 and L.valid(nu,w) and w>=tuple(-i for i in w[::-1])]
        fs=[]
        for w in ws:fs+=M.forms(nu,w)
        return fs
    finally:L.E.higher=orig
@cache
def table(rows,seeds):
    if rows==(-1,):gs=((0,1),(13,12))
    else:gs=(rows,)
    records=[[D.tab(s,k) for k in gs] for s in seeds]
    return tuple(np.array([sum(v[i] for v in row)%P for row in records],dtype=np.int32).T for i in (0,1))
def input_terms(c):
    nodes,ne,ms=c;cs=Counter()
    for bits in product((0,1),repeat=ne):
        word=[];s=(-1)**sum(bits)
        for _,_,closed,slots in nodes:
            v=[2*k+j for k in closed for j in (0,1)]+[2*k+(bits[e]^end) for e,end,k in slots]
            if len(set(v))!=len(v):break
            s*=A.sg(v);word.append(tuple(sorted(v)))
        else:cs[tuple(word)]+=s
    return [(w,d) for w,d in cs.items() if d]
class Joint:
    def __init__(self,nu,N):
        self.fs=fforms(nu);self.N=N;self.nu=nu
        self.keys=sorted({k for r in self.fs for g in r for k in g})
        self.maps=np.array([[[v.get(k,0) for k in self.keys] for v in row] for row in self.fs],dtype=np.int64)
        self.groups=defaultdict(list)
        for j,key in enumerate(self.keys):
            labels=tuple((0,1,13,12)+tuple((2+i if i<3 else 6+i) for i in range(6) if mask>>i&1) for mask in key)
            self.groups[tuple(sum(i<7 for i in h) for h in labels)].append((j,labels))
        print('jet forms',nu,len(self.fs),'keys',len(self.keys),'profiles',len(self.groups),flush=True)
        self.seeds=tuple(range(72312,72312+N));self.block=tuple(range(4));self.det=(0,1,13,12)
    def eval(self,c):
        nodes,_,es=c;nc=self.nu[0];nt=len(nodes);ans=np.zeros((len(self.keys),self.N),dtype=np.int64)
        bare=[self.det if n[0] else (-1,) for n in nodes[nc:]]
        @cache
        def val(rows,v,h):
            ix,s=A.index(v);return table(rows,self.seeds)[h][ix]*s[:,None]%P
        ext=1
        for e in es:ext=ext*val(self.det,tuple(2*q+b for q in sorted(e) for b in (0,1)),0)%P
        for word,s in input_terms(c):
            lc=[sum(i%2==0 for i in v) for v in word]
            de=[abs(l-2) if rows==self.det else min(l,2-l) for l,rows in zip(lc[nc:],bare)]
            if sum(de)>1:continue
            fix=ext
            for i,(rows,h) in enumerate(zip(bare,de)):fix=fix*val(rows,word[nc+i],h)%P
            for profile,bs in self.groups.items():
                dx=[abs(l-b) for l,b in zip(lc,profile)]
                if sum(dx)+sum(de)!=1:continue
                for j,rs in bs:
                    v=fix
                    for k,rows in enumerate(rs):v=v*val(rows,word[k],dx[k])%P
                    ans[j]=(ans[j]+s*v.sum(axis=0))%P
        val.cache_clear()
        return (self.maps@(ans*((-1)**len(es)))%P).transpose(1,0,2).reshape(self.maps.shape[1],-1)
def run(spec,N,lim,Jn):
    nu=tuple(map(int,spec));J=Joint(nu,Jn)
    if not J.fs:return
    base=M.Mixed.evaluate
    def both(self,c):return np.column_stack((base(self,c),J.eval(c)))
    M.Mixed.evaluate=both
    try:return M.run(nu,N,lim,prefix='B5-4D-mixed-jet'+str(Jn)+'-')
    finally:M.Mixed.evaluate=base
if __name__=='__main__':
    for spec in sys.argv[1:]:
        s,n,k,j=spec.split(':');print(run(s,int(n),int(k),int(j)),flush=True)
