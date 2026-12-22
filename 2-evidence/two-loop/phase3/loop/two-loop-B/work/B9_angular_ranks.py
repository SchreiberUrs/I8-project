"""Exact normalizer multiplicities, ambient kernels and rank of each zero-recoil conversion block."""
import B9_angular_blocks as br
from B9_angular_singlets import np,parts,restrictions,branch,leading_shapes,W,Path,hashlib,json
from itertools import combinations,product
from functools import cache
from collections import Counter
from fractions import Fraction as Q
from B8_nine_plane_d9 import PACK
from flint import fmpq_mat

def wedge5(h):
    v=[(0,)*5]+[tuple(s*int(j==i) for j in range(5)) for i in range(5) for s in (-1,1)]
    return Counter(tuple(map(sum,zip(*x))) for x in combinations(v,h))
@cache
def tensor5(mu,h):
    r=(9,7,5,3,1);out=Counter()
    for w,c in WED5[h].items():
        d=[2*(x+y)+z for x,y,z in zip(mu,w,r)]
        if len(set(map(abs,d)))!=5:continue
        s=(-1)**(sum(x<0 for x in d)+sum(abs(d[i])<abs(d[j]) for i,j in combinations(range(5),2)))
        k=tuple((a-b)//2 for a,b in zip(sorted(map(abs,d),reverse=True),r))
        out[k]+=c*s
    assert all(v>=0 for v in out.values())
    return +out
WED5={h:wedge5(h) for h in range(1,12)}
@cache
def strip(l,h):
    v=l+(0,)*(11-len(l));rows=[]
    for ix in combinations(range(11),h):
        a=tuple(n+(i in ix) for i,n in enumerate(v))
        if all(x>=y for x,y in zip(a,a[1:])):rows.append(tuple(x for x in a if x))
    return rows
def ambient(D):
    tab={():Counter({(0,)*5:1})}
    for d in range(1,D+1):
        for l in sorted(parts(d,11)):
            h=len(l);a=tuple(x-1 for x in l if x>1);s=Counter()
            for nu,c in tab[a].items():
                for t,b in tensor5(nu,h).items():s[t]+=b*c
            for k in strip(a,h):
                if k!=l:s.subtract(tab[k])
            assert all(x>=0 for x in s.values())
            tab[l]=+s
    return tab
def trace(pack,nu):
    lo=np.maximum(pack[:,None,1:],nu[None,:,:])
    hi=np.broadcast_to(pack[:,None,:4],lo.shape).copy()
    hi[:,:,1:]=np.minimum(hi[:,:,1:],nu[None,:,:3])
    d=hi-lo
    ok=np.all((d>=0)&(d%2==0),axis=2)
    parity=(pack.sum(axis=1)[:,None]-nu.sum(axis=1)[None,:]+lo.sum(axis=2))%2
    return ok*(1-2*parity)
def det(M):
    return Q(str(fmpq_mat([[str(x) for x in row] for row in M]).det()))
@cache
def b4_value(n):
    z=tuple(map(Q,(2,3,5,7)));rho=(7,5,3,1)
    return det([[x**(2*y+k)-x**(-2*y-k) for x in z] for y,k in zip(n,rho)])/det([[x**k-x**-k for x in z] for k in rho])
def b5_tw_value(m):
    z=tuple(map(Q,(2,3,5,7,1)));rho=(9,7,5,3,1)
    return (-1)**sum(m)*det([[x**(2*y+k)+x**(-2*y-k) for x in z] for y,k in zip(m,rho)])/det([[x**k+x**-k for x in z] for k in rho])
def main():
    D=20;sub=restrictions(D);big=ambient(D)
    ls=[l for l in sub if len(l)<=8]
    nus=sorted(set().union(*(set(v) for v in sub.values())))
    U=np.asarray(nus,dtype=np.int64);A=np.asarray([[sub[l].get(n,0) for n in nus] for l in ls],dtype=np.int64)
    for l,b in big.items():
        assert br.dim_a(l,11)==sum(br.bdim(m)*c for m,c in b.items())
    hold=[t+(0,)*(5-len(t)) for i in range(7) for t in parts(i,5)]
    T=trace(np.asarray(hold),U)
    for j,m in enumerate(hold):
        assert sum(int(t)*b4_value(nu) for t,nu in zip(T[j],nus) if t)==b5_tw_value(m)
    mu=[t+(0,)*(5-len(t)) for d in range(36) for t in parts(d,5,20)]
    primary=[(m,f) for m in range(2,11) for f in range(0,m+1,2)]
    ix={(m,f):[i for i,l in enumerate(ls) if len(l)<=min(m-1,8 if m<10 else 5) and sum(l)==20-f//2]
           for m,f in primary}
    maxima={};locations={};normmax={};tallies=Counter()
    for j in range(0,len(mu),96):
        pack=np.asarray(mu[j:j+96],dtype=np.int64)
        even=branch(pack,U);tw=trace(pack,U)
        assert np.all(abs(tw)<=even) and np.all((even+tw)%2==0)
        for m,f in primary:
            ids=ix[m,f];d=20-f//2
            conn=(even+(-1)**d*tw)//2
            dom=A[ids,:]@conn.T
            base=np.asarray([[big[ls[t]].get(tuple(q),0) for q in pack] for t in ids],dtype=np.int64)
            rank=dom-base
            assert np.all(rank>=0)
            for h in range(m-f+1):
                c=m-f-h
                js=np.flatnonzero(leading_shapes(pack,h,c,f))
                if not len(js):continue
                small=rank[:,js];a,b=np.unravel_index(small.argmax(),small.shape);v=int(small[a,b]);key=(h,c,f)
                normmax[key]=max(normmax.get(key,0),int(dom[:,js].max()))
                if v>maxima.get(key,-1):
                    maxima[key]=v;locations[key]=[ls[ids[a]],mu[j+int(js[b])],int(dom[a,js[b]]),int(base[a,js[b]])]
                if m==10 and (h,c,f) in ((1,9,0),(0,10,0)):
                    tallies[str(key)]+=int((small>0).sum())
    by_ar={}
    for m in range(2,11):
        k=max((t for t in maxima if sum(t)==m),key=maxima.get)
        by_ar[m]=dict(max_rank=maxima[k],fields=k,attaining=locations[k],
            max_domain=max(normmax[t] for t in normmax if sum(t)==m))
    actual={str(k):dict(max_rank=maxima[k],max_domain=normmax[k],attaining=locations[k],
            nonzero_pairs=tallies[str(k)]) for k in ((0,10,0),(1,9,0))}
    out=W/'B9-angular-ranks.json'
    out.write_text(json.dumps(dict(by_arity=by_ar,upper=actual,
        by_content={','.join(map(str,k)):dict(rank_bound=v,max_domain=normmax[k],example=locations[k]) for k,v in maxima.items()},
        twined_character_checks=len(hold),lambda_limit='at most m-1 rows and at most 8; upper ten-field input at most 5',
        inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
                (Path(__file__),W/'B9-angular-singlets.json',W/'B9_angular_blocks.py',W/'B9_angular_singlets.py',
                 W/'B9-zero-recoil.json',PACK)}),separators=(',',':'))+'\n',encoding='utf-8')
    print(by_ar,actual,hashlib.sha256(out.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
