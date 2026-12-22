"""Independent Cartan integration and folded Weyl alternants for A20's internal factors.

Use the one-sided Weyl denominator on the entire product torus. Ordinary Schur
values use Frobenius hooks. Folded characters use Chebyshev alternants expanded
in regular Schur functions, including at repeated eigenvalues.
"""
from functools import cache
from itertools import combinations, permutations
from math import gcd, isqrt, prod
from pathlib import Path
import argparse
import json

import numpy as np
from B18_flags import WORK, cases, conjugate, publish, trim


@cache
def signed_permutations(n):
    return tuple((p,(-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:]))
                 for p in permutations(range(n)))


def exact_det(m):
    return sum(sign*prod(m[i][v] for i,v in enumerate(q)) for q,sign in signed_permutations(len(m)))


def scalar_dim(s,n):
    from fractions import Fraction
    sh=s+(0,)*(n-len(s))
    return int(prod(Fraction(sh[i]-sh[j]+j-i,j-i) for i in range(n) for j in range(i+1,n)))


def isprime(n):
    return n>1 and all(n%a for a in range(2,isqrt(n)+1))


def eligible(period):
    k=300000//period+1
    while True:
        p=k*period+1
        if isprime(p):
            yield p
        k+=1


def cyc(N,p):
    if N==1:
        return np.array([1],dtype=np.int64)
    for trial in range(2,p):
        w=pow(trial,(p-1)//N,p)
        fac=[d for d in range(2,N+1) if N%d==0 and isprime(d)]
        if all(pow(w,N//d,p)!=1 for d in fac):
            return np.array([pow(w,j,p) for j in range(N)],dtype=np.int64)
    raise ValueError('root of unity')


def complete_power(power,p):
    ident=np.ones_like(power[0])
    h=[ident]; e=[ident]
    for j in range(1,len(power)):
        hh=sum(power[k]*h[j-k]%p for k in range(1,j+1))%p
        ee=sum(((-1)**(k-1))*(power[k]*e[j-k]%p) for k in range(1,j+1))%p
        h.append(hh*pow(j,-1,p)%p)
        e.append(ee*pow(j,-1,p)%p)
    return Schur(h,e,p)


class Schur:
    def __init__(self,h,e,p):
        self.h,self.e,self.p=h,e,p
        self.hooks={}
        self.values={():h[0]}
    @classmethod
    def of(cls,values,p,d=14):
        unit=np.ones_like(values[0])
        h=[unit]+[np.zeros_like(unit) for j in range(d)]
        e=[unit]+[np.zeros_like(unit) for j in range(d)]
        for x in values:
            for j in range(d,0,-1):
                e[j]=(e[j]+x*e[j-1])%p
            for j in range(1,d+1):
                h[j]=(h[j]+x*h[j-1])%p
        return cls(h,e,p)
    def hook(self,a,b):
        key=(a,b)
        if key not in self.hooks:
            self.hooks[key]=sum((-1)**k*(self.h[a+1+k]*self.e[b-k]%self.p)
                                for k in range(b+1))%self.p
        return self.hooks[key]
    def __call__(self,shape):
        s=trim(shape)
        if s in self.values:
            return self.values[s]
        c=conjugate(s)
        arms=tuple(v-i-1 for i,v in enumerate(s) if v>i)
        legs=tuple(v-i-1 for i,v in enumerate(c) if v>i)
        base=np.zeros_like(self.h[0])
        for perm,sg in signed_permutations(len(arms)):
            term=self.h[0]
            for i,k in enumerate(perm):
                term=term*self.hook(arms[i],legs[k])%self.p
            base+=sg*term
        self.values[s]=base%self.p
        return self.values[s]


@cache
def alternant(shape,rank,kind):
    """Weyl polynomial after pairing inverse eigenvalues; kind B or C."""
    a=shape+(0,)*(rank-len(shape))
    degree=tuple(x+rank-1-j for j,x in enumerate(a))
    top=max(degree,default=0)
    pol=[[1],[int(kind=='B'),1]]
    while len(pol)<=top:
        first=[0]+pol[-1]
        second=pol[-2]
        for i,q in enumerate(second):
            first[i]-=q
        pol.append(first)
    ans=[]
    for ascending in combinations(range(top+1),rank):
        powers=ascending[::-1]
        coeff=exact_det([[pol[d][m] if m<len(pol[d]) else 0 for d in degree] for m in powers])
        if coeff:
            s=trim(tuple(x-rank+1+j for j,x in enumerate(powers)))
            ans.append((s,coeff))
    return tuple(ans)


def folded(u,shape,rank,kind):
    return sum(c*u(s) for s,c in alternant(shape,rank,kind))%u.p


def nine(N,M,p,reflected,keys,fixed):
    root=cyc(N,p)
    phase=cyc(M,p)
    imaginary=int(cyc(4,p)[1])
    if reflected:
        assert M==1
    sizes=[len(keys),len(fixed)]
    result=[np.zeros(d,dtype=np.int64) for d in sizes]
    # The full periodic torus and one copy of the Weyl alternant suffice.
    for offset in range(0,N*N,96):
        ix=np.arange(offset,min(offset+96,N*N))
        x,y=ix//N,ix%N
        b=len(x)
        weight=np.ones(b,dtype=np.int64)
        for alpha in (2*x,2*y,x+y,x-y):
            weight=weight*(1-root[alpha%N])%p
        s=root[np.stack((x,-x,y,-y))%N]
        si=s[[1,0,3,2]]
        v=root[np.stack((0*x,x+y,x-y,y-x,-x-y))%N]
        char_v=Schur.of((-v)%p if reflected else v,p)
        if reflected:
            f=np.concatenate((imaginary*s%p,-imaginary*s%p))
            X=s*s%p
            Xi=si*si%p
            spin=np.ones(b,dtype=np.int64)
            for a,ai in zip(s,si):
                spin=spin*(a+ai)%p
        else:
            yvec=(s[:,:,None]*phase[None,None,:]%p).reshape(4,-1)
            invphase=phase[(-np.arange(M))%M]
            iyvec=(si[:,:,None]*invphase[None,None,:]%p).reshape(4,-1)
            f=np.concatenate((yvec,(s[:,:,None]*invphase[None,None,:]%p).reshape(4,-1)))
            X=-yvec*yvec%p
            Xi=-iyvec*iyvec%p
            spin=np.ones(b*M,dtype=np.int64)
            for q,iq in zip(yvec,iyvec):
                spin=spin*(q-iq)%p
        char_f=Schur.of(f,p)
        char_u=Schur.of((X+Xi)%p,p)
        body={}
        for mu,nu in keys:
            if mu not in body:
                body[mu]=(char_f(conjugate(mu)).reshape(b,M).sum(axis=1)%p)*weight%p
        for i,(mu,nu) in enumerate(keys):
            result[0][i]+=int((body[mu]*char_v(nu)%p).sum())%p
        twist={}
        for i,(mu,nu) in enumerate(fixed):
            if mu not in twist:
                rr=len(mu);cols=conjugate(mu)+(0,)*8
                sh=trim(tuple((2*cols[k]-rr)//2 for k in range(4)))
                assert all(x>=0 for x in sh)
                val=folded(char_u,sh,4,'C' if rr%2 else 'B')
                if rr%2:
                    val=val*spin%p
                twist[mu]=val.reshape(b,M).sum(axis=1)%p*weight%p
            result[1][i]+=int((twist[mu]*char_v(nu)%p).sum())%p
    div=pow(N*N*M,-1,p)
    return [x%p*div%p for x in result]


def registry():
    allkeys=set();selfdual=set()
    for n,j,A,mu,nu in cases():
        allkeys.add((mu,nu))
        if 2*A==20-j and mu==tuple(8-q for q in mu[::-1]):
            selfdual.add((mu,nu))
    return sorted(allkeys),sorted(selfdual)


def calculate():
    from math import lcm
    keys,fixed=registry()
    bound=max(scalar_dim(conjugate(mu),8)*scalar_dim(nu,5) for mu,nu in keys)
    output=[];periods=[]
    for reflected in (False,True):
        N,M=37,1 if reflected else 31
        prime_product=1
        values=[np.zeros(len(section),dtype=object) for section in (keys,fixed)]
        primes=[]
        for p in eligible(lcm(N,M,4)):
            part=nine(N,M,p,reflected,keys,fixed)
            for dest,new in zip(values,part):
                dest+=prime_product*((new.astype(object)-dest)*pow(prime_product,-1,p)%p)
            primes.append(p)
            prime_product*=p
            if prime_product>2*bound:
                break
        for i,v in enumerate(values):
            values[i]=np.array([int(x-prime_product if 2*x>prime_product else x) for x in v],dtype=np.int64)
            assert all(abs(int(x))<=bound for x in values[i])
        second=(41,1 if reflected else 37)
        p2=next(eligible(lcm(*second,4)))
        independent=nine(*second,p2,reflected,keys,fixed)
        assert all(np.array_equal(w%p2,t) for w,t in zip(values,independent))
        output.append(values)
        periods.append({'grid':[N,M],'primes':primes,'modulus':str(prime_product),'second_grid_prime':[*second,p2]})
        print('Connected/paired-reflected character',reflected,'verified',flush=True)
    ref={key:i for i,key in enumerate(fixed)}
    out=[]
    for i,(mu,nu) in enumerate(keys):
        c,d=(int(z[0][i]) for z in output)
        assert c>=abs(d) and (c+d)%2==0
        inv=(c+d)//2
        entry=[list(mu),list(nu),c,d,inv]
        if (mu,nu) in ref:
            k=ref[mu,nu]
            r,s=(int(z[1][k]) for z in output)
            assert abs(r)<=c and abs(s)<=c and (r-s)%2==0
            entry.extend([r,s,min(inv,(abs(r)+abs(s))//2)])
        out.append(entry)
    return {'rows':out,'dimension_majorant':bound,'sampling':periods,
            'independent_method':'one-sided full Cartan integration, Frobenius hooks and confluent folded Weyl alternants'}


if __name__=='__main__':
    opt=argparse.ArgumentParser()
    opt.add_argument('--verify',action='store_true')
    out=calculate()
    publish('B18-nine-characters.json',out,opt.parse_args().verify)
    print(len(out['rows']),'integral internal factors including all fixed sectors',flush=True)

