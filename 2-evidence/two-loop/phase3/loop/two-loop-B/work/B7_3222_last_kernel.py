"""The finite coefficient kernel for hardening the last middle slot."""
from B7_middle_velocity import ROOT,np,centered,fmpz_mat,mod,gram
from B5_soft_mixed_shift import Mixed,slot,mapslot,roots,add
from B5_soft_clifford_modules import diff,W,Vwt,vops,P
from B5_soft_mixed_character import tens
from B5_soft_top_pair_basis import Product
from B5_soft_tate_rational import recon,lift,words
from flint import fmpq_mat
from collections import Counter,defaultdict
from types import SimpleNamespace
from itertools import product,permutations
from functools import cache
from fractions import Fraction as F
from math import prod,lcm
from pathlib import Path
from hashlib import sha256
import sys,json
S=(1,1,1);Z=(0,0,0)
def weight_mult(ch,a):
    rho=(5,3,1);n=0
    for p in permutations(range(3)):
        sign=(-1)**sum(i>j for h,i in enumerate(p) for j in p[h+1:])
        for ss in product((-1,1),repeat=3):
            k=tuple(a[h]+rho[h]-ss[h]*rho[p[h]] for h in range(3))
            n+=sign*prod(ss)*ch[k]
    return n
class Last(Mixed):
    def __init__(self):
        self.dual=False;self.cap=(2,2,4,4);self.g=7
    def ds(self,n):
        return [d for d in product(range(3),(2,),range(5),range(5)) if sum(d)==n]
    @cache
    def factor(self,i,d):
        if i==0:
            m=slot('large',d,False,7);return SimpleNamespace(weights=-m.weights,A=-np.array([centered(m.A[o]).T for o in range(6)]))
        if i==1:return SimpleNamespace(weights=Vwt,A=vops)
        m=mod('extra',d);return SimpleNamespace(weights=m.weights,A=centered(m.A))
    def module(self,d,i):return self.factor(i,d[i])
    @cache
    def links0(self,d,a,o,i,charge):
        if charge:
            if i==1 or d[i]>=self.cap[i]:return None
            e=list(d);e[i]+=1;e=tuple(e)
            A=centered(mapslot('large',e[0],False,7)[o]).T if i==0 else centered(diff('extra',d[i])[o])
            A=A*(-1)**sum(d[:i]);wt=tuple(W[o])
        else:e=d;A=self.module(d,i).A[o];wt=roots[o]
        ar,_=self.indices(d,a);rr,ix=self.indices(e,add(a,wt));rs=[];cs=[];vs=[]
        for y,x in zip(*np.nonzero(A)):
            jj=np.flatnonzero(ar[:,i]==x);tmp=ar[jj].copy();tmp[:,i]=y
            rs.extend(ix[tuple(j)] for j in tmp);cs.extend(jj);vs.extend([int(A[y,x])]*len(jj))
        return e,len(rr),tuple(np.array(v,np.int32) for v in (rs,cs,vs))
    @cache
    def ch(self,d):
        return tens([Counter(map(tuple,self.module(d,i).weights)) for i in range(4)])
    def operate(self,d,a,H,o,charge=False):
        out={}
        for i in range(4):
            t=self.links0(d,a,o,i,charge)
            if t is None:continue
            e,n,(r,c,v)=t
            if e not in out:out[e]=np.zeros((n,H.shape[1]),np.int64)
            np.add.at(out[e],r,v.astype(np.int64)[:,None]*H[c])
        return out
    @cache
    def highest(self,d,a):
        ns=SimpleNamespace(keys=(d,a),ids=lambda k:self.indices(d,k),rank_hw=lambda k:weight_mult(self.ch(d),k))
        def links(k,o):
            seq=[self.links0(d,k,o,i,False) for i in range(4)]
            return seq[0][1],tuple(np.concatenate([x[2][j] for x in seq]) for j in range(3))
        ns.links=links;H=lift(Product.highest(ns,a))
        for o in range(3):assert not np.any(self.operate(d,a,H,o)[d])
        return H
    def lowspin(self,d,H):
        memo={(): (S,H)}
        def rep(w):
            if w not in memo:
                p,v=rep(w[:-1]);o=w[-1];memo[w]=add(p,roots[o]),self.operate(d,p,v,o)[d]
            return memo[w]
        terms=[(w,recon(x)) for w,x in words(1)[0]]
        den=lcm(*(x.denominator for w,x in terms))
        return den,sum(int(x*den)*rep(w)[1] for w,x in terms)
def measure(m,g):
    a=S if g else Z;n=0;data={}
    for d in m.ds(4+g):
        H=m.highest(d,a);w=H.shape[1]
        if not w:continue
        pieces=[(Z,H)] if not g else []
        if g:
            den,L=m.lowspin(d,H);pieces=[(S,den*H),((-1,-1,-1),L)]
        for wt,vec in pieces:
            for o in (0,7):
                for e,v in m.operate(d,wt,vec,o,True).items():
                    if np.any(v):data.setdefault((e,add(wt,W[o])),[]).append((n,v))
        print('degree',g,'configuration',d,'highest',w,flush=True);n+=w
    G=fmpz_mat(n,n)
    for k,blocks in data.items():
        A=np.zeros((blocks[0][1].shape[0],n),np.int64)
        for j,v in blocks:A[:,j:j+v.shape[1]]+=v
        bound=int(np.abs(A).max(initial=0))
        if len(A)*bound*bound<2**62:G+=fmpz_mat((A.T@A).tolist())
        else:
            U=fmpz_mat(A.tolist());G+=U.transpose()*U
    return n,G.rank()
def run():
    m=Last()
    for g,a in enumerate((Z,S)):
        vals=[(d,m.ch(d)[a],weight_mult(m.ch(d),a)) for d in m.ds(4+g)]
        print(g,'configuration sizes',vals,flush=True)
    if 'size' in sys.argv:return
    n,r=measure(m,0);h,s=measure(m,1);result=h-r-s;assert result>=0
    doc=dict(ghost0=n,ghost1=h,incoming_rank=r,outgoing_rank=s,H1=result,
        inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),ROOT/'B5_soft_tate_maps.py',ROOT/'B5_soft_clifford_modules.py',ROOT/'B5_soft_mixed_shift.py')})
    q=ROOT/'B7-3222-last-kernel.json';q.write_text(json.dumps(doc,indent=1)+'\n')
    print('third kernel',n,h,r,s,result,sha256(q.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()
