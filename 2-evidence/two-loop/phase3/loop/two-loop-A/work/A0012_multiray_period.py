"""Exact conditional short Gaussian and Dirichlet-projective integrator for
rank-k tangent long paths with one common transverse three-form."""
from A0012_fp_chain import projective,Q,comb,factorial,prod,rising,defaultdict,cache
from flint import fmpz_mpoly_ctx
from itertools import product
from random import Random
from time import perf_counter
def dtype(k):return (1,1,-1,-1,-1,-1)[:k]
def inputs(k):
    if k==1:return [(v,) for v in (1,3,4,5,7,9,-2,-3,-8,-16)]
    rng=Random(92163+k);v=[tuple(int(i==j) for i in range(k)) for j in range(k)]
    v += [tuple(rng.randrange(-4,5) for j in range(k)) for i in range(9-k)]
    v.append(tuple(-sum(w[j] for w in v) for j in range(k)))
    return v
def shifts(inp):
    q=[(0,)*len(inp[0])]
    for p in inp:q.append(tuple(a+b for a,b in zip(q[-1],p)))
    assert not any(q[-1]) and len(set(q[:-1]))==len(q)-1;return q
def algebra(k):
    R=fmpz_mpoly_ctx.get(tuple('x'+str(i) for i in range(k))+('B','O'))
    g=R.gens();return R,g[:k],g[-2],g[-1]
@cache
def radial(d,n):
    v,w=1,0
    for i in range(n):v,w=(d+2*i)*v,(d+2*i)*w+2*v
    return v,w
@cache
def oned(a,eta):
    return [(a-2*l,l,comb(a,2*l)*prod(range(1,2*l,2))*eta**l) for l in range(a//2+1)]
def exp_poly(poly,k):
    data=defaultdict(lambda:[0,0]);signs=dtype(k)
    for powers,v in poly.terms():
        a=tuple(map(int,powers));b,o=a[-2:];v=int(v)*radial(3,b)[0];u,du=radial(8-k,o)
        for x in product(*(oned(i,s) for i,s in zip(a,signs))):
            key=(tuple(w[0] for w in x),b+o+sum(w[1] for w in x));w=v*prod(z[2] for z in x)
            d=data[key];d[0]+=w*u;d[1]+=w*du
    return data
@cache
def multinorm(h,eta):
    ans=[]
    def go(pre,h):
        i=len(pre)
        if i+1==len(eta):
            u=pre+(h,);ans.append((tuple(2*z for z in u),prod(s**e for s,e in zip(eta,u))*factorial(sum(u))//prod(map(factorial,u))));return
        for j in range(h+1):go(pre+(j,),h-j)
    go((),h);return ans
def moments(states):
    k=len(states[0]);sg=dtype(k)
    vv=[tuple(q)+(sum(s*u*u for s,u in zip(sg,q)),) for q in states if any(q)]
    @cache
    def hh(i,x):
        if i==0:return int(not any(x))
        ans=hh(i-1,x);v=vv[i-1]
        for j,w in enumerate(x):
            if w and v[j]:ans+=v[j]*hh(i,x[:j]+(w-1,)+x[j+1:])
        return ans
    @cache
    def avg(x):
        return Q(hh(len(vv),x)*prod(map(factorial,x)),rising(len(states),sum(x)))
    @cache
    def M(e,h,p):
        return sum((w*avg(tuple(i+j for i,j in zip(e,u))+(p,)) for u,w in multinorm(h,sg)),Q(0))
    return M,hh
def project(states,rows):
    # row=(short pairs, t-power, polynomial expectation dict, plain and differentiated multipliers).
    k=len(states[0]);lines=len(states);M,H=moments(states);routed=defaultdict(lambda:[Q(0),Q(0)])
    for pair,v,D,m,dm in rows:
        if not (m or dm):continue
        for (e,r),(w,dw) in D.items():
            if not (w or dw):continue
            j=11-(lines+2)+r+pair
            if j<0:continue
            n=sum(e)
            for h in range(j+1):
                u=Q((-1)**(n+h+j)*comb(j,h),factorial(j)*2**(r+pair))*M(e,h,j-h)
                a=routed[j,n,r,v,h];a[0]+=u*w*m;a[1]+=u*(dw*m+w*dm)
    res=[Q(0),Q(0)]
    for (j,n,r,v,h),a in routed.items():
        f=projective(lines,j,n,r,v,h)
        for i in range(2):res[i]+=a[i]*f
    return res,dict(dirichlet_recurrence_states=H.cache_info().currsize,dirichlet_queries=M.cache_info().currsize,projective_keys=len(routed))

