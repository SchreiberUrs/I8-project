"""Test and reconstruct the second-middle lift using the seven-dimensional kernel at deficit two."""
from B7_middle_velocity import Exact,mod,centered,ROOT,gram,np,add,W
from B6_split_to_unit import mapped,sgn
from B6_splitframe import coord
from B5_soft_clifford_modules import Vwt,vops,eye,masks
from B5_soft_mixed_shift import slot,P,roots,product
from B5_soft_mixed_character import tens,inv as invchar
from collections import Counter,defaultdict
from functools import cache
from fractions import Fraction as F
from flint import fmpq_mat,fmpz_mat
from pathlib import Path
from hashlib import sha256
import sys,json
class Kernel(Exact):
    def __init__(self):
        super().__init__(('large','mid','mid','extra'),7,True)
        self.cap=(2,4,2,4);self.degree=8
    def ds(self,n):
        return [d for d in product(range(3),range(5),(2,),range(5)) if sum(d)==n]
    def module(self,d,i):
        if i!=2:return super().module(d,i)
        class Vector:pass
        m=Vector();m.weights=-Vwt;m.A={o:-vops[o].T for o in range(6)}
        return m
    def link(self,d,a,o,i,c=False):
        if c and i==2:return None
        return super().link(d,a,o,i,c)
    @cache
    def H(self,d):
        from B5_soft_top_pair_basis import Product
        from types import SimpleNamespace
        ns=SimpleNamespace(keys=d)
        ns.ids=lambda a:self.indices(d,a)
        ns.rank_hw=lambda a:invchar(tens([Counter(map(tuple,-self.module(d,i).weights)) for i in range(4)]))
        def links(a,o):
            seq=[self.link(d,a,o,i) for i in range(4)]
            return seq[0][1],tuple(np.concatenate([x[2][j] for x in seq]) for j in range(3))
        ns.links=links
        result=Product.highest(ns,(0,0,0))
        print('exact scalar block lift',d,result.shape,flush=True)
        return result
def size():
    m=Kernel()
    for d in m.ds(m.degree):
        ws=[Counter(map(tuple,-m.module(d,i).weights)) for i in range(4)]
        ch=tens(ws);print('kernel',d,'weight zero',ch[0,0,0],'scalar',invchar(ch),flush=True)
@cache
def high(k,word):
    d=8-word.bit_count();mat=centered(slot(k,d,False,7).C)
    # Pair the ambient functional against the (non-orthonormal) primal basis.
    for j,w in enumerate(masks(8,d)):
        u,sg=mapped(w)
        if 255^u==word:
            sign=sg*(-1)**(d*(d-1)//2)*sgn(u,word)
            return [(int(a),int(mat[j,a])*sign) for a in np.flatnonzero(mat[j])]
    raise ValueError
@cache
def low(ch,w):
    d=(4 if ch==-1 else 2)-w.bit_count();m=mod('extra',d);ls=masks(8,2-d)
    entries=[(b,mask) for b in range(7) for mask in ls]+[(-1,mask) for mask in masks(8,4-d)]
    match=[(j,s) for j in m.rows for b,mask in (entries[j],) for u,s in (mapped(mask),) if (b,u)==(ch,w)]
    if not match:return []
    j,sign=match[0];R=fmpq_mat(m.C[m.rows].tolist()).inv();n=m.rows.index(j)
    return [(h,sign*F(str(R[h,n]))) for h in range(R.nrows()) if R[h,n]]
def target(m,items,o):
    index=coord()[0][o^7]
    arr={}
    for i,a,b,w,val in items:
        if i!=index:continue
        u0=(w>>24)&255;u1=(w>>16)&255;u3=w&255
        d=(8-u0.bit_count(),8-u1.bit_count(),2,(4 if a==-1 else 2)-u3.bit_count())
        if d not in arr:arr[d]=defaultdict(F)
        assert sum(d)==m.degree+1
        sign=(-1)**(d[0]*d[1]+(d[0]+d[1])*d[3])
        for (j0,a0),(j1,a1),(j3,a3) in product(high('large',u0),high('mid',u1),low(a,u3)):
            arr[d][j0,j1,b,j3]+=sign*F(val)*a0*a1*a3
    from math import lcm
    den=lcm(*(v.denominator for t in arr.values() for v in t.values()))
    out={}
    for d,terms in arr.items():
        ids,ix=m.indices(d,tuple(W[o]));u=np.zeros((len(ids),1),np.int64)
        for jj,v in terms.items():
            if v:
                assert jj in ix,(d,jj,'wrong torus weight')
                assert (den*v).denominator==1,(d,v)
                u[ix[jj],0]=int(den*v)
        if np.any(u):out[d]=u
    return out
def run():
    m=Kernel();p=ROOT/'B7-3222-second-obstruction.json';ob=json.loads(p.read_bytes())['obstruction']
    v=target(m,ob,7);assert v
    print('reduced target',len(v),sum(np.count_nonzero(x) for x in v.values()),flush=True)
    n,t=m.start();D=m.apply((0,0,0),t,7)
    rag=[]
    for d in sorted(set(v)|set(D)):
        l=len(m.indices(d,tuple(W[7]))[0]);x=D.get(d,np.zeros((l,n),np.int64));b=v.get(d,np.zeros((l,1),np.int64))
        rag.append(np.column_stack([x,b]))
    M=gram(rag,n+1);G=fmpq_mat(M);H=fmpq_mat([r[:n] for r in M.tolist()[:n]])
    rk=H.rank();ext=G.rank();print('second lift',n,rk,ext,flush=True)
    out=dict(scalar_primitive_dimension=n,differential_rank=rk,augmented_rank=ext,
             inputs={f.name:sha256(f.read_bytes()).hexdigest() for f in (Path(__file__),p,ROOT/'B7_3222_second.py')})
    if rk==ext:
        U,_=G.rref();coeff=[F(0)]*n
        for row in U.tolist():
            j=next((j for j,x in enumerate(row) if x),None)
            if j is not None:
                assert j<n
                coeff[j]=F(str(row[-1]))
        sol=fmpq_mat([[str(x)] for x in coeff]+[['-1']]);assert not any(G*sol)
        out['correction']=list(map(str,coeff))
    dst=ROOT/'B7-3222-second-lift.json';dst.write_text(json.dumps(out,indent=1)+'\n');print(sha256(dst.read_bytes()).hexdigest(),flush=True)

if __name__=='__main__':
    if 'size' in sys.argv:size()
    else:run()
