"""Exact B5 weight-character arithmetic, independent of Lie packages.
Coordinates are twice orthogonal weights. Newton identities give symmetric
powers; the Weyl denominator gives highest-weight multiplicities.
No floating-point arithmetic is used. A_n's claimed decomposition is
cross-checked against the established equivariant free resolution.
"""
from itertools import product,permutations,combinations,combinations_with_replacement
from collections import Counter
from fractions import Fraction
from math import comb
from pathlib import Path
import numpy as np,json,time
root=Path(__file__).parent
zero=(0,)*5
vec=[zero]+[tuple(s*2 if j==i else 0 for j in range(5)) for i in range(5) for s in [-1,1]]
spin=list(product([-1,1],repeat=5))
def exterior(weights,n):
    return Counter(tuple(sum(v[j] for v in vs) for j in range(5)) for vs in combinations(weights,n))
F=exterior(vec,4);wedge={n:exterior(vec,n) for n in range(5)}

class Char:
    def __init__(self,ar,lo):self.ar=np.asarray(ar,dtype=np.int64);self.lo=np.array(lo,dtype=np.int64)
    def sparse(self):
        return {tuple(map(int,self.lo+2*np.array(i))):int(self.ar[i]) for i in zip(*np.nonzero(self.ar))}
    def at(self,ws):
        ws=np.asarray(ws,dtype=np.int64);ids=(ws-self.lo)//2
        valid=np.all((ws-self.lo)%2==0,axis=1)&np.all(ids>=0,axis=1)&np.all(ids<np.array(self.ar.shape),axis=1)
        out=np.zeros(len(ws),dtype=np.int64);out[valid]=self.ar[tuple(ids[valid].T)];return out
    def dim(self):return int(self.ar.sum())

def fromdict(d):
    keys=np.array(list(d),dtype=np.int64);lo=keys.min(axis=0);hi=keys.max(axis=0)
    ar=np.zeros(tuple((hi-lo)//2+1),dtype=np.int64)
    for w,c in d.items():ar[tuple((np.array(w)-lo)//2)]+=c
    return Char(ar,lo)

def add(*terms):
    lo=np.min([ch.lo for co,ch in terms],axis=0)
    hi=np.max([ch.lo+2*(np.array(ch.ar.shape)-1) for co,ch in terms],axis=0)
    ar=np.zeros(tuple((hi-lo)//2+1),dtype=np.int64)
    for co,ch in terms:
        start=(ch.lo-lo)//2
        ar[tuple(slice(int(s),int(s+n)) for s,n in zip(start,ch.ar.shape))]+=co*ch.ar
    return Char(ar,lo)

def multiply(a,b):
    if np.count_nonzero(a.ar)<np.count_nonzero(b.ar):a,b=b,a
    ar=np.zeros(tuple(np.array(a.ar.shape)+np.array(b.ar.shape)-1),dtype=np.int64)
    for index in zip(*np.nonzero(b.ar)):
        ar[tuple(slice(i,i+n) for i,n in zip(index,a.ar.shape))]+=int(b.ar[index])*a.ar
    return Char(ar,a.lo+b.lo)

def symmetric(weights,nmax):
    d=Counter(weights) if not isinstance(weights,dict) else weights
    mn=np.min(list(d),axis=0);mx=np.max(list(d),axis=0)
    hs=[fromdict({zero:1})]
    for n in range(1,nmax+1):
        ar=np.zeros(tuple((n*(mx-mn))//2+1),dtype=np.int64);lo=n*mn
        for k in range(1,n+1):
            ch=hs[n-k]
            for w,c in d.items():
                start=(ch.lo+k*np.array(w)-lo)//2
                ar[tuple(slice(int(s),int(s+sz)) for s,sz in zip(start,ch.ar.shape))]+=c*ch.ar
        assert np.all(ar%n==0);ar//=n
        assert np.all(ar>=0) and int(ar.sum())==comb(sum(d.values())+n-1,n)
        hs.append(Char(ar,lo))
    return hs

rho=np.array([9,7,5,3,1],dtype=np.int64)
weyl=[];wsigns=[]
for perm in permutations(range(5)):
    parity=(-1)**sum(perm[i]>perm[j] for i in range(5) for j in range(i+1,5))
    for signs in product([-1,1],repeat=5):
        weyl.append(rho[list(perm)]*np.array(signs));wsigns.append(parity*np.prod(signs))
weyl=np.array(weyl);wsigns=np.array(wsigns,dtype=np.int64)
def multiplicity(ch,highest):return int(ch.at(np.array(highest)+rho-weyl)@wsigns)
def dim_irrep(highest):
    l=np.array(highest)+rho;d=Fraction(1)
    for i in range(5):
        d*=Fraction(int(l[i]),int(rho[i]))
        for j in range(i+1,5):d*=Fraction(int(l[i]**2-l[j]**2),int(rho[i]**2-rho[j]**2))
    assert d.denominator==1;return int(d)
def decompose(ch):
    hi=int(max(ch.lo+2*(np.array(ch.ar.shape)-1)));parity=int(ch.lo[0]%2)
    out={}
    for h in combinations_with_replacement(range(parity,hi+1,2),5):
        h=h[::-1];m=multiplicity(ch,h)
        assert m>=0,(h,m)
        if m:out[h]=m
    assert sum(m*dim_irrep(h) for h,m in out.items())==ch.dim()
    return out

def run():
    start=time.time();V=fromdict(Counter(vec));S=fromdict(Counter(spin));one=fromdict({zero:1})
    ext={n:fromdict(d) for n,d in wedge.items()}
    fs=symmetric(F,4);ss=symmetric(spin,9)
    assert [ss[n].dim() for n in range(10)]==[comb(31+n,n) for n in range(10)]
    sv2=symmetric(vec,2)[2];traceless=add((1,sv2),(-1,one))
    res={0:one,2:add((-1,V)),4:add((1,V),(1,ext[2])),5:add((-1,S)),
         6:add((-1,one),(-1,ext[3]),(-1,traceless)),7:multiply(V,S),9:add((-1,multiply(V,S)))}
    AA={n:add(*[(1,multiply(ss[n-k],ch)) for k,ch in res.items() if k<=n]) for n in range(10)}
    adecomp={}
    for n,ch in AA.items():
        got=decompose(ch);want={tuple([n,n]+[n-2*a]*3):1 for a in range(n//2+1)}
        assert got==want,(n,got,want)
        adecomp[n]={'dimension':ch.dim(),'irreps':{str(h):m for h,m in got.items()}}
    print('A DECOMPOSITION CHECKED THROUGH DEGREE 8',time.time()-start,flush=True)
    rhochar=multiply(add((1,ext[2]),(-1,V)),S);assert rhochar.dim()==1408
    spaces={'primitive':(6,multiply(fs[4],V)), 'normal':(7,multiply(fs[4],S)),
            'source':(7,multiply(multiply(fs[3],rhochar),V)), 'scalar':(8,fs[4])}
    counts={}
    for name,(n,ch) in spaces.items():
        split=[multiplicity(ch,[n,n]+[n-2*a]*3) for a in range(n//2+1)]
        counts[name]={'dimension':sum(split),'split':split}
        print('SPACE',name,counts[name],flush=True)
    H1=add((1,AA[8]),(1,AA[2]),(-1,ss[8]),(1,multiply(V,ss[6])),
           (-1,multiply(ext[2],ss[4])),(1,multiply(ext[3],ss[2])),(-1,ext[4]))
    hdec=decompose(H1);fdec=decompose(fs[4])
    cycle=sum(m*fdec.get(h,0) for h,m in hdec.items())
    print('H1 cycles',cycle,'normal image',counts['primitive']['dimension']-cycle,flush=True)
    H1next=add((1,AA[9]),(1,AA[3]),(-1,ss[9]),(1,multiply(V,ss[7])),
           (-1,multiply(ext[2],ss[5])),(1,multiply(ext[3],ss[3])),(-1,multiply(ext[4],ss[1])))
    nextdec=decompose(H1next);sourcefields=multiply(fs[3],rhochar)
    nextcount=sum(m*multiplicity(sourcefields,h) for h,m in nextdec.items())
    print('SOURCE N-VALUED SPACE',nextcount,flush=True)
    report={'method':__doc__,'A_from_Movshev_Proposition_53_resolution':adecomp,'spaces':counts,
            'H1_total_degree_8_dimension':H1.dim(),'H1_irreps':{str(h):m for h,m in hdec.items()},
            'Sym4F_irreps':{str(h):m for h,m in fdec.items()},'cycles':cycle,
            'normal_image':counts['primitive']['dimension']-cycle,'source_N_valued_dimension':nextcount,
            'H1_total_degree_9_irreps':{str(h):m for h,m in nextdec.items()},'seconds':time.time()-start}
    (root/'b5_character_audit.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    np.savez_compressed(root/'b5_character_weights.npz',H1=H1.ar,H1_lo=H1.lo,Sym4F=fs[4].ar,Sym4F_lo=fs[4].lo)
    return report
if __name__=='__main__':run()
