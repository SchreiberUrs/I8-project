"""SO(9) x SO(2) angular conversion block bounds including ordinary CJS field content."""
import B9_angular_blocks as br
from B9_angular_blocks import W, np, parts, restrictions, comb, Path, hashlib, json
from itertools import combinations,permutations
from collections import Counter
from functools import cache
from fractions import Fraction as Q
from math import prod

def cumulative(d,k):
    # Number of bounded compositions of total at most k into four parts, by inclusion-exclusion.
    coeff=np.asarray([comb(i,4) if i>=4 else 0 for i in range(128)],dtype=np.int64)
    v=np.zeros_like(k)
    for size in range(5):
        for J in combinations(range(4),size):
            cut=sum((d[:,:,i]+1 for i in J),np.zeros_like(k))
            v+=(-1)**size*coeff[np.maximum(k-cut+4,0)]
    return v
def branch(pack,nu):
    lo=np.maximum(pack[:,None,1:],nu[None,:,:])
    hi=np.broadcast_to(pack[:,None,:4],lo.shape).copy()
    hi[:,:,1:]=np.minimum(hi[:,:,1:],nu[None,:,:3])
    d=hi-lo
    ok=(d>=0).all(axis=2)
    d=np.maximum(d,0)
    b=np.minimum(pack[:,None,4],nu[None,:,3])
    s=d.sum(axis=2)
    val=(cumulative(d,(s+b)//2)-cumulative(d,(s-b-1)//2))*ok
    assert np.all(val>=0)
    return val

def wgroup(m,n,z):
    # Independent signed Weyl determinant compared at rational torus values z.
    from flint import fmpq_mat
    def h(k):
        return sum((z**(2*i-k) for i in range(k+1)),Q(0))
    rows=[[h(m[j]-n[i]+i-j) for j in range(5)] for i in range(4)]
    rows.append([h(m[j]+4-j)+h(m[j]+3-j) for j in range(5)])
    return Q(str(fmpq_mat([[str(u) for u in row] for row in rows]).det()))
def splitting(m,n,z):
    h=[m[0]]+[min(m[i],n[i-1]) for i in range(1,4)]
    l=[max(m[i+1],n[i]) for i in range(4)];b=min(m[4],n[3])
    return prod(sum((z**(2*r-x+y) for r in range(x-y+1)),Q(0)) for x,y in zip(h,l))*sum(z**r for r in range(-b,b+1))
def leading_shapes(m,h,c,f):
    # Dominance of the tensor product highest weight; doubled to keep spinor top weights integral.
    sumtop=[4*h+2*c+3*f,2*c+f,2*c+f,f,f]
    test=np.cumsum(np.asarray(sumtop,dtype=np.int64))
    return (2*m.cumsum(axis=1)<=test[None,:]).all(axis=1)
def main():
    from B8_nine_plane_d9 import PACK
    from random import Random
    r=Random(35718)
    res=restrictions(20)
    ls=[l for l in res if len(l)<=8]
    nus=sorted(set().union(*(set(v) for v in res.values())))
    U=np.asarray(nus,dtype=np.int64);A=np.asarray([[res[l].get(n,0) for n in nus] for l in ls],dtype=np.int64)
    idx={d:[i for i,l in enumerate(ls) if sum(l)==d] for d in range(21)}
    mu=[t+(0,)*(5-len(t)) for d in range(36) for t in parts(d,5,20)]
    good=[]
    for _ in range(250):
        m=r.choice(mu)
        # Choose an intermediate D5 and B4 highest weight to exercise nonzero branching as well.
        c=[r.randint(m[i+1],m[i]) for i in range(4)]+[r.randint(-m[4],m[4])]
        n=tuple(r.randint(abs(c[i+1]),c[i]) for i in range(4))
        if len(good)%4==3:
            n=r.choice(nus)
        for z in (Q(2),Q(3,2)):
            assert wgroup(m,n,z)==splitting(m,n,z)
        good.append((m,n))
    possible=[(h,c,f) for f in range(0,11,2) for h in range(11-f) for c in range(11-f-h) if h+c+f>=2]
    maxima={};witness={}
    for j in range(0,len(mu),96):
        pack=np.asarray(mu[j:j+96],dtype=np.int64)
        B=branch(pack,U)
        for f in range(0,11,2):
            d=20-f//2;I=idx[d];H=A[I,:]@B.T
            for h,c,k in possible:
                if k!=f:continue
                ix=np.flatnonzero(leading_shapes(pack,h,c,f))
                if not len(ix):continue
                T=H[:,ix];a,b=np.unravel_index(T.argmax(),T.shape)
                val=int(T[a,b]);key=(h,c,k)
                if val>maxima.get(key,-1):
                    maxima[key]=val;witness[key]=(ls[I[a]],mu[j+int(ix[b])])
    by_ar={}
    for m in range(2,11):
        k=max((v for v in maxima if sum(v)==m),key=maxima.get)
        by_ar[m]={'bound':maxima[k],'fields':k,'representations':witness[k]}
    out=W/'B9-angular-singlets.json'
    out.write_text(json.dumps(dict(by_arity=by_ar,by_content={','.join(map(str,k)):v for k,v in maxima.items()},
            check_count=2*len(good),normal='SO2 zero weight',inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
            for p in (Path(__file__),W/'B9_angular_blocks.py',W/'B9-angular-blocks.json',PACK)}),
            separators=(',',':'))+'\n',encoding='utf-8')
    print(by_ar,hashlib.sha256(out.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()
