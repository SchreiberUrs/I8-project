"""Open, punctured and formal scalar windows in the one-soft hard-first filtration."""
from soft_jet_branch import *
from functools import cache
from pathlib import Path
from collections import defaultdict
import json
posroots=[tuple(2*int(i==j) for i in range(4)) for j in range(4)]
posroots+=[tuple(2*(int(k==i)+z*int(k==j)) for k in range(4)) for i,j in combinations(range(4),2) for z in (-1,1)]
@cache
def weight(lam,mu):
    mu=sort(mu)
    if mu==lam:return 1
    if any(sum(mu[:i])>sum(lam[:i]) for i in range(1,5)) or any((x-y)%2 for x,y in zip(lam,mu)):return 0
    denom=norm(add(lam,R))-norm(add(mu,R));assert denom>0
    v=0
    for a in posroots:
        w=add(mu,a)
        while norm(w)<=norm(lam):
            v+=2*sum(x*y for x,y in zip(w,a))*weight(lam,sort(w))
            w=add(w,a)
    assert v%denom==0 and v>=0,(lam,mu,v,denom)
    return v//denom
from itertools import permutations
perm4=list(permutations(range(4)));rho4=(6,4,2,0)
denom4=[(parity(p),sub(rho4,tuple(rho4[i] for i in p))) for p in perm4]
cew=[tuple(-2*int(k==i) for k in range(4)) for i in range(4)]
cew+=[tuple(-2*int(k in p) for k in range(4)) for p in combinations(range(4),2)]
ce=[Counter(tuple(map(sum,zip(*I))) if I else (0,0,0,0) for I in combinations(cew,q)) for q in range(11)]
@cache
def ce_weyl(q):
    A=Counter()
    for w,c in ce[q].items():
        for sg,delta in denom4:A[sub(delta,w)]+=sg*c
    return {w:c for w,c in A.items() if c}
def symtype(j,k,dual):
    u=2*(k-j if dual else -j-k)
    if u%4:return None
    d=u//4
    return (d,d,d,d-2*k) if dual else (d+2*k,d,d,d)
@cache
def rawmult(lam,q,j,k,dual):
    A=symtype(j,k,dual)
    if A is None:return 0
    out=sum(sg*weight(lam,sort(add(A,w))) for w,sg in ce_weyl(q).items())
    assert out>=0
    return out
def hard_window(lam,Wh,t):
    m=3;pos=[];pun=[];op=[];zer=[]
    for q in range(11):
        g=t-q;D=Wh-1+g
        if D<0:continue
        for a in range(1,1+(16+sum(lam)//2+Wh+1+3*g-3*m)//3):
            j=3*a-Wh-1-3*g+3*m
            for p in (0,3):
                b=a-p;ell=a+D-m-2*p;k=ell if p==0 else -ell-4
                if k<0 or D-p<0:continue
                n=rawmult(lam,q,j,k,bool(p))
                if n:pos.append((q,j,a,p,k,n))
    for q,w in kostant(lam):
        j=-sum(w)//2
        for p in (0,3):
            g=t-q-p;D=Wh-1+g;num=Wh+1+3*g+j-3*m
            if D<0 or num%3:continue
            a=num//3;ell=a+D-m;k=ell if p==0 else -ell-4
            if k>=0 and symtype(j,k,bool(p))==w:pun.append((q,j,a,p,k))
    zer=list(zero(lam,20-Wh,t))
    sr=add(lam,R)
    for i in range(4):
        for sign in (1,-1):
            q=i if sign==1 else 7-i
            w=sub((sign*sr[i],)+sr[:i]+sr[i+1:],R)
            if not w[1]==w[2]==w[3]:continue
            num=3*m+1-2*Wh+w[0]
            if num%3==0 and Wh-1+num//3>=0 and num//3+q==t:op.append((q,num//3,w))
    return dict(positive=pos,punctured=pun,zero=zer,open=op)
if __name__=='__main__':
    import sys
    spec=sys.argv[1] if len(sys.argv)>1 else 'rho';l=int(sys.argv[2]) if len(sys.argv)>2 else 0
    maxs={'F':2,'rho':3,'R':4}[spec]+2*l
    out=[]
    for s in range(maxs+1):
        for lam,mult in branch(spec,l,s).items():
            windows={t:hard_window(lam,20-s,t) for t in (-1,0,1,2)}
            out.append(dict(s=s,lam=lam,mult=mult,windows=windows))
            z=windows[1]
            print(s,lam,'H1 windows',len(z['zero']),len(z['positive']),len(z['punctured']),len(z['open']),'punct0',len(windows[0]['punctured']),flush=True)
    Path(__file__).with_name(f'soft-hard-{spec}{l}.json').write_text(json.dumps(out,indent=1))
