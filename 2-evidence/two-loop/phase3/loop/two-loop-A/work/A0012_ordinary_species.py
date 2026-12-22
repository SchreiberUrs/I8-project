"""Complete labeled, oriented ordinary theta census with physical external fields.
Flat simple gauges; reducible form ghosts are triangular and the Lorentz doublet is algebraic.
"""
import physical_gravitino_cut
from flint import fmpz_mpoly_ctx
from A0012_tree_transport import root
from functools import cache
from itertools import product
from math import factorial,prod
from time import perf_counter
import json
CAP=10
R=fmpz_mpoly_ctx.get(('metric','form','spin','insertions'))
O=R.constant(0);I=R.constant(1);BASE=2520
def comps(n):
    for h in range(n+1):
        for c in range(n-h+1):yield h,c,n-h-c
def ordinary(slots,dat):
    h,c,s=dat
    return root(tuple(slots)+('H',)*h+('C',)*c+('S',)*s)
def FP(out,inc,dat):
    h,c,s=dat
    if out==inc=='v':return h==1 and c==s==0
    if out!=inc:return s==1 and c==0
    return ((h>=1 and c==s==0) or (c==1 and s==0) or (c==0 and s==2))
def insert(fields,dat):
    a,b,c=dat;return a+fields.count('H'),b+fields.count('C'),c+fields.count('S')
@cache
def vertex(slots,fam):
    d={}
    for n in range(CAP+1):
        for v in comps(n):
            if fam=='P':
                if not ordinary(slots,v):continue
            else:
                # First two symbols identify the outgoing antighost and incoming ghost.
                if not FP(slots[0],slots[1],insert(slots[2:],v)):continue
            degree=int(len(slots)==2)
            if degree and n==0:continue
            d[(*v,degree)]=BASE**n//prod(factorial(i) for i in v)
    return R.from_dict(d)
def truncate(p):
    return R.from_dict({w:v for w,v in p.terms() if sum(w[:3])<=CAP})
def orient(idx,fam):
    if fam=='F':return ''.join(idx)
    return ''.join(sorted(idx))
def inverse(spec,kind):
    K=[[vertex(orient((i,j),kind),kind) for j in spec] for i in spec]
    S=[[I if i==j else O for j in spec] for i in spec];T=S
    for n in range(CAP):
        T=[[truncate(sum((T[i][a]*K[a][j] for a in range(len(spec))),O)) for j in range(len(spec))] for i in range(len(spec))]
        S=[[a+b for a,b in zip(x,y)] for x,y in zip(S,T)]
    return S
def contract(C,G,spaces):
    A=C
    for i in range(3):
        new={};v=G[i]
        for k in product(*(range(n) for n in spaces)):
            new[k]=truncate(sum((A[(*k[:i],j,*k[i+1:])]*v[j][k[i]] for j in range(spaces[i])),O))
        A=new
    return A
def unpack(poly):
    raw={}
    for (h,c,s,e),v in poly.terms():
        factor=factorial(h)*factorial(c)*factorial(s);den=BASE**(h+c+s)
        n=int(v)*factor
        assert n%den==0
        raw[int(h),int(c),int(s),int(e)+3]=int(n//den)
    return raw
def census():
    ps='HCS';gs='vw';P=inverse(ps,'P');G=inverse(gs,'F')
    idx=list(product(range(3),repeat=3))
    C={k:vertex(orient(tuple(ps[i] for i in k),'P'),'P') for k in idx}
    A=contract(C,[P]*3,(3,3,3))
    res=unpack(truncate(sum((A[k]*C[k] for k in idx),O)))
    idx=list(product(range(3),range(2),range(2)))
    H={(i,a,b):vertex(gs[a]+gs[b]+ps[i],'F') for i,a,b in idx}
    A=contract(H,[P,list(zip(*G)),G],(3,2,2))
    fp=unpack(truncate(sum((A[i,a,b]*H[i,b,a] for i,a,b in idx),O)))
    # Physical path 0 and one directed ghost orientation are fixed in fp.
    return res,fp
def main():
    t=perf_counter();p,f=census();groups={}
    for h,c,s in sorted({k[:3] for k in list(p)+list(f)}):
        assert s%2==0
        groups[f'{h},{c},{s}']=[[e,p.get((h,c,s,e),0),f.get((h,c,s,e),0)] for e in range(3,h+c+s+4) if p.get((h,c,s,e),0) or f.get((h,c,s,e),0)]
    print(json.dumps(dict(census=groups,external_order='metric,three-form,gravitino',counts='E, three numbered physical paths, one physical path numbered zero and one orientation of ghost cycle (multiply ghost count by six for all path roles)',
       scope='all field-derivative tensor words before component zeros; causal graph factors and fermionic signs must be applied in the sum',seconds=perf_counter()-t),indent=2))
if __name__=='__main__':main()

