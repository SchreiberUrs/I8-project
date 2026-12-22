"""Unoriented orthogonal three-plane spherical branches, including the improper eight-dimensional element."""
from collections import Counter,defaultdict
from itertools import permutations,product
from random import Random
from time import perf_counter
import json
from A0022_orthogonal import *
def coefficients(s,types):
    rho=(3,2,1);W=[(tuple(v[i]*sg[i] for i in range(3)),(-1)**sum(v[i]>v[j] for i in range(3) for j in range(i))*prod(sg))
        for v in permutations(rho) for sg in product((-1,1),repeat=3)]
    # The previous sign counts increasing pairs relative to descending rho.
    assert dict(W)[rho]==1 and len(dict(W))==48
    by=defaultdict(Counter)
    for w in product(range(s+1),repeat=4):
        a,b,c,d=w;e=(sum(w)-2*s,a+b-c-d,a-b+c-d);by[e][tuple(sorted(w))]+=1
    out=[]
    for a,b,v in types:
        t=Counter()
        for w,sg in W:
            k=tuple(i+j-h for i,j,h in zip((a,b,0),rho,w))
            for h,z in by[k].items():t[h]+=sg*z
        out.append({h:v for h,v in t.items() if v})
    return out
def compute(n,ref):
    s=n-4;types=ref['spherical']
    if s==0:return [[0,0,2,2,2]]
    coeff=coefficients(s,types);cands=sorted(v for v in partitions_box(s,8) if sum(v)<=4*s and not sum(v)%2 and len(v)+sum(x>=2 for x in v)<=s)
    d=len(cands)
    def sample(p):
        rng=Random(516+n);M=[];rhs=[]
        for i in range(3*d+9):
            flip=s%2==0 and i%2;e=[1,-1] if flip else ([1] if s%2 else [])
            while len(e)<s:
                x=rng.randrange(2,p-1);e+=[x,pow(x,-1,p)]
            hh=hroots(e,8+s+1,p);M.append([schur(x,hh,True,p) for x in cands])
            es=[1]+[0]*s
            for v in e:
                for h in range(s,0,-1):es[h]=(es[h]+v*v*es[h-1])%p
            rhs.append([sum(u*prod(es[x] for x in h) for h,u in co.items())%p for co in coeff])
        A=nmod_mat(M,p);Y=nmod_mat(rhs,p);rr,r=A.transpose().rref();assert r==d
        idx=[next(j for j in range(rr.ncols()) if rr[i,j]) for i in range(d)]
        L=nmod_mat([M[i] for i in idx],p).solve(nmod_mat([rhs[i] for i in idx],p));assert A*L==Y
        return [[((int(L[i,j])+p//2)%p)-p//2 for i in range(d)] for j in range(len(types))]
    z=sample(1000000007);control=sample(1000003);L=[crossed(n,(12,12)+v) for v in cands];out=[]
    assert all(x%1000003==c%1000003 for a,b in zip(z,control) for x,c in zip(a,b))
    for (a,b,v),co in zip(types,z):
        t=sum(x*l for x,l in zip(co,L));assert abs(t)<=v and not (v-t)%2,(n,a,b,v,t)
        out.append([a,b,v,t,(v+abs(t))//2])
    return out
def main():
    controls();st=perf_counter();old=load('A0022-three-spherical');by={}
    for n in range(4,10):
        z=compute(n,old['rows'][str(n)])
        by[n]=dict(spherical_and_twined=z,below_boost={w:sum(t for a,b,d,v,t in z if not a%2 and a<w) for w in (2,4,6,8,10,12)})
    print(json.dumps(dict(rows=by,seconds=perf_counter()-st,
         trace='On the improper eight-space, the residual oscillator has folded C3 character z^(-2s) product_(v in eig M,a,b=+-1)(1+v^2 z x^a y^b). Opposite scalar lifts give the same even-degree bounds.'),indent=2))
if __name__=='__main__':main()



