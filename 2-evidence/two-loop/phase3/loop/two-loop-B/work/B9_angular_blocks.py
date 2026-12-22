"""A uniform block-size bound for converting the zero-recoil adjoint to pure weight minus two."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
from collections import Counter
from functools import cache
from itertools import combinations
from math import prod, comb
from fractions import Fraction
from pathlib import Path
import hashlib,json
import numpy as np

W=Path(__file__).resolve().parent
def parts(n,rows,first=None):
    if n==0:
        yield ()
    elif rows:
        for v in range(1,min(n,first if first is not None else n)+1):
            for tail in parts(n-v,rows-1,v):
                yield (v,)+tail
def dim_a(l,n):
    p=l+(0,)*(n-len(l))
    return prod(Fraction(p[i]-p[j]+j-i,j-i) for i,j in combinations(range(n),2))
def dim_b(l):
    n=len(l)
    r=tuple(2*(n-i)-1 for i in range(n))
    x=tuple(2*l[i]+r[i] for i in range(n))
    return prod(Fraction(a,b) for a,b in zip(x,r))*prod(Fraction(x[i]**2-x[j]**2,r[i]**2-r[j]**2)
                                                        for i,j in combinations(range(n),2))
@cache
def wedge(j):
    weights=[(0,)*4]+[tuple(s*int(k==i) for k in range(4)) for i in range(4) for s in (1,-1)]
    return Counter(tuple(sum(a) for a in zip(*w)) for w in combinations(weights,j))
@cache
def tensor(l,j):
    out=Counter()
    for a,m in wedge(j).items():
        v=[2*(x+y)+r for x,y,r in zip(l,a,(7,5,3,1))]
        if len(set(map(abs,v)))<4:
            continue
        sign=(-1)**(sum(t<0 for t in v)+sum(abs(v[i])<abs(v[k]) for i,k in combinations(range(4),2)))
        dom=tuple((x-r)//2 for x,r in zip(sorted(map(abs,v),reverse=True),(7,5,3,1)))
        out[dom]+=m*sign
    assert all(v>=0 for v in out.values())
    return +out
@cache
def vertical(l,h):
    a=l+(0,)*(9-len(l));out=[]
    for s in combinations(range(9),h):
        b=tuple(v+(i in s) for i,v in enumerate(a))
        if all(x>=y for x,y in zip(b,b[1:])):
            out.append(tuple(t for t in b if t))
    return out
def restrictions(D):
    res={():Counter({(0,0,0,0):1})}
    for d in range(1,D+1):
        for l in sorted(parts(d,9)):
            h=len(l);a=tuple(x-1 for x in l if x>1)
            br=Counter()
            for nu,c in res[a].items():
                for t,n in tensor(nu,h).items():
                    br[t]+=c*n
            for k in vertical(a,h):
                if k!=l:
                    br.subtract(res[k])
            assert all(t>=0 for t in br.values())
            res[l]=+br
        print('degree',d,'calculated',len(res),flush=True)
    return res
@cache
def bdim(nu):
    return int(dim_b(nu))
def main():
    res=restrictions(20)
    # Two more derivatives would add rows, but the actual ordinary ghost-zero polarizations stop at twenty.
    assert all(sum(bdim(nu)*n for nu,n in br.items())==dim_a(l,9) for l,br in res.items())
    nus=sorted(set().union(*(set(v) for v in res.values())))
    ls=[l for l in res if len(l)<=8]
    A=np.asarray([[res[l].get(n,0) for n in nus] for l in ls],dtype=np.int64)
    U=np.asarray(nus,dtype=np.int64)
    mu=[t+(0,)*(5-len(t)) for d in range(39) for t in parts(d,5,22)]
    globalmax=0;where=None;per_size={}
    for j in range(0,len(mu),128):
        pack=np.asarray(mu[j:j+128],dtype=np.int64)
        # Each intermediate D5 highest weight independently interlaces the B5 and B4 endpoints.
        lo=np.maximum(pack[:,None,1:],U[None,:,:])
        hi=np.broadcast_to(pack[:,None,:4],lo.shape).copy()
        hi[:,:,1:]=np.minimum(hi[:,:,1:],U[None,:,:3])
        B=np.maximum(hi-lo+1,0).prod(axis=2)*(2*np.minimum(pack[:,None,4],U[None,:,3])+1)
        block=A@B.T
        a,b=np.unravel_index(block.argmax(),block.shape)
        if int(block[a,b])>globalmax:
            globalmax=int(block[a,b]);where=(ls[a],mu[j+b])
        for d in range(21):
            ix=[i for i,l in enumerate(ls) if sum(l)==d]
            w=int(block[ix,:].max())
            per_size[d]=max(per_size.get(d,0),w)
    assert where is not None
    # Independent small branching checks via dimensions, before dropping the normal SO(2) singlet condition.
    for m in [(0,0,0,0,0),(1,0,0,0,0),(1,1,1,0,0),(2,0,0,0,0),(2,2,1,1,0),(1,1,1,1,1)]:
        total=0
        for n in nus:
            lo=[max(m[i+1],n[i]) for i in range(4)]
            hi=[m[0]]+[min(m[i],n[i-1]) for i in range(1,4)]
            total+=bdim(n)*prod(max(h-l+1,0) for l,h in zip(lo,hi))*(2*min(m[4],n[3])+1)
        assert total==dim_b(m)
    out=W/'B9-angular-blocks.json'
    out.write_text(json.dumps(dict(max_bound=globalmax,max_pair=where,by_derivative_degree=per_size,
        shapes=len(ls),external_shapes=len(mu),so9_types=len(nus),
        multiplicity_at_worst={','.join(map(str,n)):int(v) for n,v in res[where[0]].items()},
        definition='SO9 Hom upper bound before imposing SO2 charge, the normalizer component or statistics',
        inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
                (Path(__file__),W/'B9-zero-recoil.json',W/'B9-young-gram.json')}),separators=(',',':'))+'\n',encoding='utf-8')
    print(globalmax,where,per_size,hashlib.sha256(out.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()
