"""Ray degree and pure-fibre Clifford resolution for a fixed soft boost deficit."""
from collections import Counter
from functools import cache
from pathlib import Path
from soft_hard_windows import branch,dim,vector_product,kostant,hard_window,symtype,rawmult,ce_weyl,add,sort
from soft_ray_gluing import even,odd,punct
import json,sys

@cache
def fibre(k,par):
    out=Counter()
    for a in (odd if par else even):out.update(vector_product(a,k))
    return out

def slot(n,k):
    out=Counter()
    specs=[('rho',(n-3)//2)] if n%2 else [('F',(n-2)//2),('R',(n-4)//2)]
    for l,d in specs:
        if n>=k and d>=0:out.update(branch(l,d,min(k,n-k)))
    return out

@cache
def resolution(k):
    """E1 upper bound for true n-cohomology of K_odd ⊗ Sym^k V."""
    out=Counter()
    for r in range(11):
        for lam,mult in fibre(k,r%2).items():
            for h,w in kostant(lam):
                q=h-r
                if q<0:continue
                v=tuple(z+r+1 for z in w)
                out[q,v]+=mult
    return out

def top(k,t):
    W=17-k
    a0=[]
    for (q,w),m in resolution(k).items():
        j=-sum(w)//2;g=t-q;D=W-1+g
        if D<0 or W-8+3*g+j:continue
        if (sum(w)-4*w[0])//2-3<=D<=(sum(w)-4*w[-1])//2+7:
            a0.append((q,j,D,w,m))
    return sorted(a0)

def glued(k,t):
    W=17-k
    return [(r,l,h) for r in range(75+k) for l in fibre(k,r%2) for h in punct(l,W+1+r,t-1)]

if __name__=='__main__':
    k=int(sys.argv[1]);rows=[]
    for n in range(max(2,k),2*k+3):
        co=slot(n,k);W=20-n+k
        for l,m in co.items():
            w=hard_window(l,W,1);prev=hard_window(l,W,0)
            if any(w.values()) or prev['punctured']:
                rows.append(dict(n=n,W=W,lam=l,m=m,h1=w,p0=prev['punctured']))
    for n in (2*k+3,2*k+4):
        assert slot(n,k)==fibre(k,n%2)
    print('finite columns',[(i['n'],i['lam'],len(i['h1']['zero']),len(i['h1']['positive']),len(i['p0'])) for i in rows],flush=True)
    topcols={t:top(k,t) for t in [-1,0,1,2]}
    print('top CE upper',[(q,j,D,l,m) for q,j,D,l,m in topcols[1]],flush=True)
    boundary=glued(k,0)
    print('top punctured H0 upper',boundary,flush=True)
    Path(__file__).with_name(f'soft-deficit-{k}.json').write_text(json.dumps(dict(rows=rows,top=topcols,gluing=boundary),indent=1))
