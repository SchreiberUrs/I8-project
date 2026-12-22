"""Arbitrary-cut resolutions of the true four soft factors on the full projective ghost P7."""
from B7_plane_torus import *
from B7_four_intrinsic_census import R
from collections import Counter
from math import factorial
import sys
def parts(n,cap=100):
    if n==0:return [()]
    return [(j,*s) for j in range(min(n,cap),0,-1) for s in parts(n-j,j)]
def zsize(v):return prod(k**j*factorial(j) for k,j in Counter(v).items())
@cache
def opts(k,w,r):
    a=2*k-2*w-2;lo=-a;top=8-a+2*w;z=[]
    for t in range(lo,r):
        if physical(k,w,2*w+2-t):z.append((t,'I',-1))
    for u in range(w+1):
        if 1<=r+a-2*u<=8:z.append((r,'K',u))
    for t in range(r,top+1):
        d=2*w+2-t
        if padded(k,w,d)>physical(k,w,d):z.append((t,'Q',-1))
    return z
@cache
def wedge(cyc):
    if not cyc:return {(0,)*7:1}
    j,e=cyc[-1];res=Counter()
    for wt,v in wedge(cyc[:-1]).items():
        for ids in combinations(range(7),e):
            a=[x+6-i+(j if i in ids else 0) for i,x in enumerate(wt)]
            if len(set(a))<7:continue
            s=(-1)**sum(x<y for i,x in enumerate(a) for y in a[i+1:])
            q=tuple(x-6+i for i,x in enumerate(sorted(a,reverse=True)))
            res[q]+=s*v
    return {q:c for q,c in res.items() if c}
@cache
def bott(q,t):
    v=(t+q[0],*(q[0]-x for x in q[::-1]));a=[x+7-i for i,x in enumerate(v)]
    if len(set(a))<8:return None
    return sum(x<y for i,x in enumerate(a) for y in a[i+1:]),tuple(x-7+i for i,x in enumerate(sorted(a,reverse=True)))
@cache
def maxwt(k,w,t,K,h):
    if K=='K':return 2*h
    a=2*k-2*w-2
    return max(2*u+min(t+a-2*u,8-(t+a-2*u)) for u in range(w+1) if 0<=t+a-2*u<=8)
@cache
def fibres(k,w,t,K,u):
    d=2*w+2-t
    if K=='K':return comb(6+u,6)
    n=physical(k,w,d);return n if K=='I' else padded(k,w,d)-n
def plane_trace(ang,cls):
    # Hard sign multiplicity paired with labelled plane highest factors.
    # The determinant exponent L is carried separately by the three-anchor frame.
    # ang consists of (alpha,length) for every soft cycle.
    L=cls;out=0
    for order,count,sg in ((1,1,1),(2,3,-1),(3,2,1)):
        z=1
        for a,j in ang:
            d=sg**j;tr=2 if j%order==0 else 0 if order==2 else -1
            u,v=1,tr
            for _ in range(a):u,v=v,tr*v-d*u
            z*=u
        out+=count*sg**(L+1)*z
    assert out%6==0;return out//6
def ledger(types,cuts,hard=True):
    groups=Counter(types);fac=prod(factorial(v) for v in groups.values());N=sum(k for k,w in types);sw=sum(w for k,w in types)
    assert N%3==0;shift=20+2*sw-2*N//3;ds=Counter();bound=Counter();exp=0
    for cls in product(*(parts(c) for c in groups.values())):
        slots=tuple((k,w,j) for (k,w),cyc in zip(groups,cls) for j in cyc)
        sym=plane_trace(tuple((3+w-k,j) for k,w,j in slots),2*N//3-1-sw) if hard else 1
        if not sym:continue
        clsize=fac//prod(zsize(p) for p in cls)
        for ns in product(*(opts(k,w,cuts[k,w]) for k,w,j in slots)):
            A=sum(j*t for (k,w,j),(t,s,h) in zip(slots,ns));susp=sum(j for (k,w,j),(t,s,h) in zip(slots,ns) if s=='Q')
            i0=shift-A-susp
            if i0>7 or i0+2<0:continue
            nK=sum(j for (k,w,j),(t,s,h) in zip(slots,ns) if s=='K')
            ks=tuple(sorted((j,t+2*k-2*w-3-2*h) for (k,w,j),(t,s,h) in zip(slots,ns) if s=='K'))
            cs=tuple(sorted((k,w,t,s,j,h) for (k,w,j),(t,s,h) in zip(slots,ns)))
            phase=(-1)**sum((j-1)*(t+(s=='Q')) for (k,w,j),(t,s,h) in zip(slots,ns))
            for q,v in wedge(ks).items():
                bi=bott(q,A-shift-nK)
                if not bi:continue
                i,wt=bi;h=i-i0
                if h not in (0,1,2):continue
                if (sum(wt)+sum(t*j for k,w,t,s,j,u in cs if s!='K'))%2:continue
                e=10+sum(wt[:4])-sum(wt[4:])+sum(j*maxwt(k,w,t,s,u) for k,w,t,s,j,u in cs)
                exp=max(exp,e)
                ds[h,i,wt,cs]+=sym*clsize*phase*v
                if all(j==1 for k,w,j in slots):
                    assert v>=0 and sym>=0
                    bound[h]+=sym*v*gl_dim(wt)*prod(fibres(k,w,t,s,u) for k,w,t,s,j,u in cs)
    return {z:t for z,t in ds.items() if t},fac,bound,exp
@cache
def tor(L,p):return T(L,p)
def recur(types,cuts,hard=True):
    ds,fac,bound,exp=ledger(types,cuts,hard);L=19
    while 2*L<=exp or not isprime(L):L+=2
    nums={};mod=1;pr=[];p=L*(10000000//L)+1
    while mod<=max(bound.values(),default=0):
        while not isprime(p):p+=L
        x=tor(L,p);v=Counter();iv=pow(fac,-1,p)
        for (h,i,wt,cs),d in ds.items():v[h,i]+=d*x.scalar(wt,cs)
        for k,b in v.items():
            u=nums.get(k,0);nums[k]=u+mod*((b*iv-u)*pow(mod,-1,p)%p)
        mod*=p;pr.append(p);p+=L
    rr=[(h,i,z) for (h,i),z in sorted(nums.items()) if z];assert all(z<=bound[h] for h,i,z in rr),(types,cuts,bound,rr)
    return dict(cuts=[(k,w,u) for (k,w),u in sorted(cuts.items())],rows=rr,dimensions=[sum(t for h,i,t in rr if h==j) for j in range(3)],period=L,primes=pr)
def run(st,mode):
    types=tuple((int(s),max(0,int(s)-3)) for s in st);result=[]
    groups=sorted(set(types))
    if mode=='full':rs=[list(range(0,2*w+5)) for k,w in groups]
    elif mode=='quick':rs=[[2,3] for k,w in groups]
    else:rs=[list(map(int,c.split(','))) for c in mode.split('/')]
    for r in product(*rs):
        z=recur(types,dict(zip(groups,r)));result.append(z);print(st,r,z['dimensions'],flush=True)
    p=R/f'B7-plane-windows-{st}-{mode.split(chr(47))[0].split(chr(44))[0]}.json';p.write_text(json.dumps(dict(data=result,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),R/'B7_plane_torus.py',R/'B7_intrinsic_char.py')}),separators=(',',':'))+'\n')
    print(sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run(sys.argv[1],sys.argv[2])
