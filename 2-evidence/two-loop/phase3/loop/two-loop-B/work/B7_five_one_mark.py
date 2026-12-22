"""Spin16 orbital positions of the five-soft chart with one distinguished intrinsic grade."""
from B7_five_soft_zero_grade import *
from functools import cache
@cache
def sym(k):return syms(k)[-1]
def addspin(chars,parity):
    weights=[v for v in product((-1,1),repeat=7) if prod(v)==(-1)**parity];r=rho(7);z=Counter()
    for lam,v in chars.items():
        for w in weights:
            a,s=orbit([x+y+b for x,y,b in zip(lam,w,r)])
            if s:z[tuple(x-y for x,y in zip(a,r))]+=s*v
    assert min(z.values(),default=0)>=0
    return {q:v for q,v in z.items() if v}
def bbd(mu,line,ks):
    lam=(2*line-ks,*mu[:-1],-mu[-1]);rr=rho(8);xx=[x+y for x,y in zip(lam,rr)]
    v,s=orbit(xx)
    if not s:return
    i=sum(xx[a]+b*xx[h]<0 for a,h in combinations(range(8),2) for b in (-1,1))
    return i,tuple(x-y for x,y in zip(v,rr))
def orbital(w):
    c0=max(0,2-w);out=[]
    for k in range(5):
        for n,K in [(c0,True),*((n,False) for n in range(c0,w+4))]:
            # Absolute parity chooses the initial even/odd spinor kernel.
            many=addspin(sym(k),(n+w)%2) if K else sym(k)
            q=4-k+(not K);A=8+n;ks=k+int(K)
            for mu,v in many.items():
                bi=bbd(mu,A-18,ks)
                if bi is None:continue
                i,l=bi;h=q+i+A-18
                if 1<=h<=3:
                    out.append(dict(h=h,w=w,k=k,n=n,K=K,i=i,D8=l,c=v,size=dim(l)))
    return out
def main():
    import sys
    w=int(sys.argv[1]) if len(sys.argv)>1 else 2
    rr=orbital(w)
    for h in (1,2,3):print('w,h',w,h,[(q['k'],q['K'],q['n'],q['i'],q['D8'],q['size']) for q in rr if q['h']==h],flush=True)
if __name__=='__main__':main()
