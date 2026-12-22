"""Special-leg Schubert bounds for the only depth-one nine-point stratum."""
from functools import cache
from itertools import product
from time import perf_counter
import json
from A0020_gale_terms import all_cases,safe,standardize

def pieri(g,p):
    if p==0:yield g;return
    def rec(i,rem,res):
        if i==len(g):
            if not rem:yield tuple(res)
            return
        cap=rem if i==0 else min(rem,g[i-1]-g[i])
        for d in range(cap+1):yield from rec(i+1,rem-d,res+[g[i]+d])
    yield from rec(0,p,[])
@cache
def side(n,j,m,mu,nu,mirror=False):
    assert n==9 and not safe(n,nu)
    if mirror:
        m=12-j-m;mu=tuple(8-q for q in reversed(mu))
    h=nu[0];A=m+4;B=20-j-A;p=3-A+2*h
    if p<0:return ()
    pad=nu+(0,)*(4-len(nu));th=tuple(h-x-2 for x in (pad[3],pad[2],pad[1]))
    assert min(th)>=0
    th=tuple(x for x in th if x)
    if sum(min(x,2) for x in th)>5:
        # On the second exceptional stratum the remaining flag is Gr(5,7).
        # The two symmetric powers of its ambient seven-space are constant.
        # Its only possible associated symbol therefore has H0 only when
        # the two quotient weights B-2h-6 dominate the leading M weight.
        if B-2*h-6>=mu[0]:return None
    out=[]
    for eta in product(*(range(min(2,x)+1) for x in th)):
        if any(a<b for a,b in zip(eta,eta[1:])):continue
        sh=tuple(x for x in eta if x);et=tuple(sum(x>=i for x in eta) for i in (1,2))
        b=sum(sh)
        for k in range(1+int(p>0)):
            w=(B-2*h-3-et[1],B-2*h-3-et[0],*mu,7-A+2*h+b+k)
            e=tuple(x+7-i for i,x in enumerate(w))
            if len(set(e))!=8 or sum(a<b0 for i,b0 in enumerate(e) for a in e[:i])!=b+k:continue
            base=tuple(x-7+i for i,x in enumerate(sorted(e,reverse=True)))
            for g in pieri(base,p-k):
                gamma=tuple(a+1 for a in g);assert sum(gamma)==32
                (_,mm,diagram),sg=standardize(gamma)
                out.append((mm,diagram,(sg+h)%2,th,sh))
    return tuple(out)
def main():
    st=perf_counter();shapes=set();summary={}
    for n,j,m,mu,nu in all_cases():
        if n!=9 or safe(n,nu):continue
        for mirror in (False,True):
            t=side(n,j,m,mu,nu,mirror)
            label='unresolved' if t is None else 'zero' if not t else 'positive'
            summary[label]=summary.get(label,0)+1
            for mm,sh,sg,th,al in t or ():shapes.add((8,mm,sh))
    print(json.dumps(dict(shapes=[[n,m,list(sh)] for n,m,sh in sorted(shapes)],cases=summary,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
