"""Build the B18 polynomial flag and horizontal resolutions without track-A code."""
from collections import Counter
from functools import cache
from itertools import product
from math import factorial
from pathlib import Path
import argparse
import json

WORK = Path(__file__).resolve().parent


def trim(shape):
    return tuple(x for x in shape if x)


@cache
def shapes(total, length, width):
    if total == 0:
        return ((),)
    if length <= 0 or total > length*width:
        return ()
    return tuple((a,)+r for a in range(min(total,width),0,-1)
                 for r in shapes(total-a,length-1,a))


@cache
def parts(n):
    return shapes(n,n,n)


def conjugate(s):
    return tuple(sum(v >= i for v in s) for i in range(1,max(s,default=0)+1))


def cases():
    for n in range(4,10):
        r = n-4
        for j in range(13 if n>=6 else 1):
            for A in range(4,(20-j)//2+1):
                B = 20-j-A
                count = 4*r+2*(A-B)
                if count < 0:
                    continue
                for s in shapes(count,r,8):
                    mu = s+(0,)*(r-len(s))
                    top = (B,B,*mu,8-A,8-A)
                    if tuple(sorted(top,reverse=True)) != top:
                        continue
                    dual = tuple(8-x for x in mu[::-1])
                    if A==B and mu<dual:
                        continue
                    for nu in shapes(j,max(0,n-5),j):
                        yield n,j,A,mu,nu


def subshapes(shape,width):
    return (trim(s) for s in product(*(range(min(x,width)+1) for x in shape))
            if all(a>=b for a,b in zip(s,s[1:])))


def interlaces(s):
    if not s:
        yield ()
        return
    for t in product(*(range(b,a+1) for a,b in zip(s,s[1:]+(0,)))):
        yield trim(t)


@cache
def four_weights(s,k):
    """Semistandard tableaux on 1,u,v,uv via horizontal strips."""
    if s and len(s)>k:
        return {}
    if k==0:
        return {(0,0):1} if not s else {}
    u,v=((0,0),(1,0),(0,1),(1,1))[k-1]
    ans=Counter()
    for t in interlaces(s):
        d=sum(s)-sum(t)
        for (x,y),mul in four_weights(t,k-1).items():
            ans[x+d*u,y+d*v]+=mul
    return dict(ans)


@cache
def two_by_two(alpha):
    weight=four_weights(conjugate(alpha),4)
    size=sum(alpha)
    out=[]
    for a,b in product(range(size//2+1),repeat=2):
        q=weight.get((a,b),0)-weight.get((a-1,b),0)-weight.get((a,b-1),0)+weight.get((a-1,b-1),0)
        assert q>=0
        if q:
            out.append(((size-a,a),(size-b,b),q))
    return out


def cohomology(weight):
    n=len(weight)
    shifted=[w-i for i,w in enumerate(weight)]
    if len(set(shifted)) < n:
        return (-1,())
    degree=0
    for i in range(1,n):
        j=i
        while j and shifted[j-1]<shifted[j]:
            shifted[j-1],shifted[j]=shifted[j],shifted[j-1]
            degree+=1
            j-=1
    return degree,tuple(w+i for i,w in enumerate(shifted))


def center(weight):
    n=len(weight)
    assert sum(weight)==4*n and min(weight)<=4<=max(weight)
    if 4-weight[-1] <= weight[0]-4:
        p=tuple(x-weight[-1] for x in weight)
        return ((n,4-weight[-1],trim(p)),weight[-1]%2)
    p=tuple(weight[0]-x for x in weight[::-1])
    return ((n,weight[0]-4,trim(p)),weight[0]%2)


@cache
def terms(n,j,A,mu,nu):
    B=20-j-A
    h=nu[0] if nu else 0
    k=n-5
    pad=nu+(0,)*(k-len(nu))
    rectangle=trim(tuple(h-x for x in pad[::-1]))
    out=[]
    for alpha in subshapes(rectangle,4):
        for left,right,mul in two_by_two(alpha):
            w=(B-2*h-right[1],B-2*h-right[0],*mu,
               8-A+2*h+left[0],8-A+2*h+left[1])
            degree,highest=cohomology(w)
            if degree==sum(alpha):
                key,sign=center(highest)
                out.append((key,(h+sign)%2,rectangle,alpha,mul))
    return tuple(out)


def rank_strata(n,nu):
    k=n-5
    h=nu[0] if nu else 0
    theta=tuple(h-q for q in reversed(nu+(0,)*(k-len(nu))))
    margins=[]
    for s in range(4):
        t=4-s
        length=sum(min(t,x) for x in theta)
        if s==0:
            margins.append((2*n-4-length,s,n,'zero'))
            continue
        if s>=2:
            for z in range(n-s):
                codim=(4-s)*n-4-s*(3-s)+(s-2)*z
                margins.append((codim-length,s,z,'ordinary'))
        if s<=2:
            for z in range(1 if s==2 else 0,n-s):
                codim=(3-s)*n-4-s*(3-s)+s*(s+1)//2+(s-1)*z
                margins.append((codim-length,s,z,'isotropic'))
    return tuple(margins)


@cache
def defect(n,j,A,mu,nu):
    h=nu[0]; B=20-j-A; order=3-A+2*h
    if order<0:
        return (0,0,0)
    pad=nu+(0,)*(4-len(nu))
    terminal=trim(tuple(h-x-2 for x in pad[:0:-1]))
    assert all(x>=0 for x in terminal)
    repeat=sum(min(x,2) for x in terminal)>5
    if repeat:
        assert B-2*h-6 < mu[0]
    stages=0
    for eta in subshapes(terminal,2):
        t=conjugate(eta)+(0,0)
        for k in range(min(order,1)+1):
            w=(B-2*h-3-t[1],B-2*h-3-t[0],*mu,7-A+2*h+sum(eta)+k)
            degree,weight=cohomology(w)
            stages+=1
            assert degree!=sum(eta)+k, (n,j,A,mu,nu,k,eta,weight)
    return 1,stages,int(repeat)


def manifest():
    keys=set()
    stats=Counter()
    deficient=[]
    for n,j,A,mu,nu in cases():
        B=20-j-A
        key,_=center((B,B,*mu,8-A,8-A))
        keys.add(key)
        stats[n]+=1
        if j:
            for key,*_ in terms(n,j,A,mu,nu):
                keys.add(key)
            margins=rank_strata(n,nu)
            assert min(x[0] for x in margins)>=1
            bad=[q for q in margins if q[0]==1]
            if bad:
                assert bad==[(1,2,1,'isotropic')] and n==9
                for a,u in ((A,mu),(B,tuple(8-x for x in mu[::-1]))):
                    result=defect(n,j,a,u,nu)
                    deficient.append((n,j,a,u,nu,*result))
    return {'case_counts':dict(stats),'crossing_shapes':sorted(keys),
            'depth_one_chiral_cases':len(deficient),'positive_order_or_zero':sum(x[-3] for x in deficient),
            'boundary_Bott_terms_checked':sum(x[-2] for x in deficient),
            'second_Grassmannian_tests':sum(x[-1] for x in deficient)}


def publish(name,result,check):
    target=WORK/name
    value=json.loads(json.dumps(result))
    if check:
        assert json.loads(target.read_bytes())==value,target
    else:
        target.write_bytes((json.dumps(value,sort_keys=True,indent=2)+'\n').encode())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--verify',action='store_true')
    a=p.parse_args()
    result=manifest()
    publish('B18-flag-enumeration.json',result,a.verify)
    print({k:len(v) if k=='crossing_shapes' else v for k,v in result.items()})

