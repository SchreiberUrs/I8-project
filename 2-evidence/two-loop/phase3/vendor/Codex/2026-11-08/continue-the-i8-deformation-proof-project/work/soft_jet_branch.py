"""Small-rank Weyl arithmetic, in doubled coordinates, for one-leg soft Taylor filtration."""
from pathlib import Path
from collections import Counter
from functools import cache
from itertools import product,combinations,permutations
from math import comb
R=(7,5,3,1)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def sort(x):return tuple(sorted(map(abs,x),reverse=True))
def norm(x):return sum(v*v for v in x)
def parity(x):return (-1)**sum(a>b for i,a in enumerate(x) for b in x[i+1:])
def reflect(u):
    if 0 in u or len(set(map(abs,u)))<len(u):return None,0
    return sub(sort(u),R),parity(tuple(-abs(v) for v in u))*(-1)**sum(v<0 for v in u)
@cache
def weights_vecsym(d):
    if d<0:return {}
    out={}
    def rec(before,left):
        if len(before)==4:
            out[tuple(2*x for x in before)]=comb(left//2+4,4);return
        for j in range(-left,left+1):rec(before+(j,),left-abs(j))
    rec((),d)
    assert sum(out.values())==comb(d+8,8)
    return out
@cache
def vector_product(lam,d):
    out=Counter();start=add(lam,R)
    for x,c in weights_vecsym(d).items():
        k,sg=reflect(add(start,x))
        if sg:out[k]+=sg*c
    out={k:c for k,c in out.items() if c}
    assert all(c>0 for c in out.values())
    return out
@cache
def branch(spec,l,s):
    head={'F':(2,2,2,2,0),'rho':(3,3,1,1,1),'R':(4,4,0,0,0)}[spec]
    lam=(head[0]+2*l,)+head[1:]
    rank5=(9,7,5,3,1);u=add(lam,rank5)
    A=Counter()
    for i in range(5):
        coef=sub(u[:i]+u[i+1:],R)
        for sign in (1,-1):
            d2=2*s-lam[0]+sign*u[i]-9
            if d2<0 or d2%2:continue
            for w,c in vector_product(coef,d2//2).items():
                A[w]+=(-1)**(i if sign>0 else 9-i)*c
    out={k:c for k,c in A.items() if c}
    assert all(c>0 for c in out.values())
    return out
def kostant(lam):
    shifted=add(lam,R)
    for s in product((-1,1),repeat=4):
        u=tuple(sorted((a*b for a,b in zip(shifted,s)),reverse=True))
        q=sum(x<0 for x in u)+sum(u[i]+u[j]<0 for i,j in combinations(range(4),2))
        yield q,sub(u,R)
def zero(lam,s,t,m=3):
    Wh=20-s
    for q,w in kostant(lam):
        g=t-q;D=Wh-1+g
        if D<0 or 2*(Wh+1+3*g-3*m)-sum(w)!=0:continue
        # Necessary evaluation at the open 3-frame even without imposing the unipotent stabilizer.
        # v has spin grades between -3 and 7 and the maximum character of w has diagonal 1,1,1,-3.
        lower=(sum(w)-4*w[0])//2-3;upper=(sum(w)-4*w[-1])//2+7
        if lower<=D<=upper:yield (q,w,D,lower,upper)
def dim(lam):
    from fractions import Fraction
    A=add(lam,R);v=Fraction(1)
    for i in range(4):
        v*=Fraction(A[i],R[i])
        for j in range(i):
            v*=Fraction(A[j]**2-A[i]**2,R[j]**2-R[i]**2)
    return int(v)
if __name__=='__main__':
    import json
    from pathlib import Path
    out=[]
    for spec in ('F','rho','R'):
        for l in range(4):
            maxs={'F':2,'rho':3,'R':4}[spec]+2*l
            rec=[]
            for s in range(maxs+1):
                for lam,c in branch(spec,l,s).items():
                    for t in (0,1):
                        for pos in zero(lam,s,t):rec.append((s,lam,c,t,*pos))
            print(spec,l,'tau-zero H1 upper windows',sum(t[3]==1 for t in rec),'H0',sum(t[3]==0 for t in rec),flush=True)
            out.append(dict(spec=spec,l=l,windows=rec))
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=1))
