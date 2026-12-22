"""Exact dimensions of the polynomial seven-leg scalar Ward complex at W20."""
from pathlib import Path
from itertools import permutations,combinations
from functools import cache
from fractions import Fraction as F
from math import prod,comb
from hashlib import sha256
import numpy as np,json,sys
R=Path(__file__).resolve().parent;L=37;N=7;maxT=42
def isprime(p):return p>1 and all(p%i for i in range(2,int(p**.5)+1))
def pw(a,n,p):
    t=np.ones_like(a)
    while n:
        if n&1:t=(t*a)%p
        a=(a*a)%p;n//=2
    return t
def dims(lam):
    rr=(9,7,5,3,1);a=[x+y for x,y in zip(rr,lam)]
    z=prod(F(x,y) for x,y in zip(a,rr))*prod(F(a[i]**2-a[j]**2,rr[i]**2-rr[j]**2) for i,j in combinations(range(5),2))
    assert z.denominator==1
    return int(z)
def specs(t):
    if t%2:return [(3,1,1,1)] if t>=3 else []
    return ([(2,2,2,0)] if t>=2 else [])+([(4,0,0,0)] if t>=4 else [])
def limit():
    # Dropping all relations and permutation symmetry bounds the desired cochains.
    D=[sum(dims((t,*s)) for s in specs(t)) for t in range(maxT+1)]
    V=[1]+[0]*maxT
    for n in range(N):V=[sum(V[k]*D[t-k] for k in range(t+1)) for t in range(maxT+1)]
    return max(V[40],32*V[41],528*V[42])
def sign(perm):return (-1)**sum(i>j for k,i in enumerate(perm) for j in perm[k+1:])
def run(p):
    r=next(x for i in range(2,p) if (x:=pow(i,(p-1)//L,p))!=1);assert pow(r,L,p)==1
    node=np.array(list(combinations(range(1,19),5)),np.int64)
    root=np.array([pow(r,j,p) for j in range(L)],np.int64)
    @cache
    def sine(j,k):return (root[(node[:,j]*k)%L]-root[(-node[:,j]*k)%L])%p
    @cache
    def cof(tail,e):
        out=[];perms=list(permutations(range(4)))
        for j in range(5):
            ids=[c for c in range(5) if c!=j];v=np.zeros(len(node),np.int64)
            for perm in perms:
                a=sign(perm)
                for h,i in enumerate(perm):a=(a*sine(ids[i],tail[h]*e))%p
                v+=a
            out.append((-1)**j*v%p)
        return out
    def alt(t,tail,e=1):return sum(a*sine(j,t*e) for j,a in enumerate(cof(tail,e)))%p
    rho=(7,5,3,1);delta=alt(9,rho)
    wt=((-delta*delta)%p)*pow(pow(L,5,p),-1,p)%p
    assert sum(map(int,wt))%p==1
    @cache
    def idelta(e):
        d=alt(9,rho,e);assert np.all(d)
        return pw(d,p-2,p)
    @cache
    def char(t,s,e):
        tail=tuple(x+y for x,y in zip(rho,s))
        return alt(t+9,tail,e)*idelta(e)%p
    # Certified grid checks for the four-form, gravitino, graviton, vector, spin.
    reps=[(2,(2,2,2,0)),(3,(3,1,1,1)),(4,(4,0,0,0)),(2,(0,0,0,0)),(1,(1,1,1,1))]
    for i,(t,s) in enumerate(reps):
        for h,(u,v) in enumerate(reps):
            if (t+u)%2:continue
            assert int((wt*char(t,s,1)%p*char(u,v,1)%p).sum()%p)==int(i==h)
    # H[n][e] has t=2*n+e, so e is the excess over one curvature per leg.
    ex=maxT-2*N;hn=[[[1]+[0]*ex][0]]
    for n in range(1,N+1):
        vals=[np.zeros(len(node),np.int64) for _ in range(ex+1)]
        for a in range(1,n+1):
            for k in range(ex//a+1):
                t=2+k;v=sum(char(t,s,a) for s in specs(t))
                if t%2 and a%2==0:v=-v
                for h in range(ex+1-a*k):
                    vals[h+a*k]+=hn[n-a][h]*v%p
        hn.append([(q%p)*pow(n,-1,p)%p for q in vals])
    # Exterior translation Koszul alternating character.
    signs=[np.ones(len(node),np.int64)]
    axes=[np.ones(len(node),np.int64)]+[root[(sg*2*node[:,j])%L] for j in range(5) for sg in (-1,1)]
    for x in axes:
        signs=[(a-b*x)%p for a,b in zip(signs+[0],[0]+signs)]
    sx=char(1,(1,1,1,1),1);sx2=char(1,(1,1,1,1),2)
    ans=[];raw=[]
    for h,gh in enumerate((1,sx,(sx*sx+sx2)%p*pow(2,-1,p)%p)):
        e=40+h-2*N;v=sum(signs[i]*hn[N][e-2*i]%p for i in range(min(11,e//2)+1))%p
        ans.append(int(((wt*gh%p)*v%p).sum()%p))
        raw.append(int(((wt*gh%p)*hn[N][e]%p).sum()%p))
    return ans,raw
def main():
    p=37*(1000000//37)+1;bound=limit();mod=1;z=[0]*6;cert=[]
    while mod<=bound:
        while not isprime(p):p+=37
        a,b=run(p);vals=a+b
        for i,v in enumerate(vals):z[i]+=mod*(((v-z[i])*pow(mod,-1,p))%p)
        cert.append([p,vals]);mod*=p;p+=37
        print('prime',cert[-1],flush=True)
    assert all(0<=x<=bound for x in z)
    assert all(x<=y for x,y in zip(z[:3],z[3:]))
    doc=dict(ward=z[:3],before_conservation=z[3:],upper_bound=bound,CRT_modulus=mod,modular_values=cert,torus_period=L,
        integral_weights='Doubled Spin11 torus coordinates; combined cochain exponents are even.',
        input_hashes={Path(__file__).name:sha256(Path(__file__).read_bytes()).hexdigest()})
    dst=R/'B7-global-dimensions.json';dst.write_text(json.dumps(doc,indent=1)+'\n')
    print('exact',z,sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
