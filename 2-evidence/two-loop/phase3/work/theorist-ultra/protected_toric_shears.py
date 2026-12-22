"""Check exact finite Poisson toric mutations, their polarized Hamiltonian limit, and regular subsets."""
from fractions import Fraction as Q
from collections import defaultdict,Counter
from itertools import permutations,combinations,product
from math import factorial,comb
K=(1,0,0,0);L=(0,1,0,0);W=((1,1,1,1),(1,1,2,1),(1,2,3,2))
def add(p,q,n=1):return tuple(x+n*y for x,y in zip(p,q))
def omega(p,q):return sum(p[j]*q[j+2]-p[j+2]*q[j] for j in range(2))
def full(p):
    P={(p,(0,)*len(W)):1}
    for j,w in enumerate(W):
        T=defaultdict(int)
        for (a,d),v in P.items():
            b=omega(a,w);assert b>=0
            for i in range(b+1):
                dd=list(d);dd[j]=i;T[add(a,w,i),tuple(dd)]+=v*comb(b,i)
        P=dict(T)
    return P
def subset(a,S):
    for i in S:a=add(a,W[i])
    return a
def coeff(p,S,order):
    v=1
    for j in order:
        if j in S:v*=omega(p,W[j]);p=add(p,W[j])
    return v
def expcoef(p,S):
    if not S:return Q(1)
    return sum(expcoef(p,S-{i})*omega(subset(p,S-{i}),W[i]) for i in S)/len(S)
def main():
    f=full(K);g=full(L);z=defaultdict(int)
    for (k,m),v in f.items():
        for (l,n),a in g.items():z[add(k,l),add(m,n)]+=v*a*omega(k,l)
    assert not any(z.values())
    allS=set(range(len(W)));perm=list(permutations(allS));h=add(K,L);H=subset(tuple(8*x for x in h),allS)
    branches=[];bad=[]
    for mask in range(1<<len(W)):
        S={j for j in allS if mask>>j&1}
        for d in range(1,8):
            x=subset(tuple(d*v for v in h),S)
            ok=any(x[i]*H[j]!=x[j]*H[i] for i,j in combinations(range(4),2))
            if not ok:bad.append((d,S))
            branches.append(x)
    assert not bad
    tests=0
    for dest in product(range(4),repeat=len(W)):
        sets=[{i for i,k in enumerate(dest) if k==j} for j in range(4)]
        p=(K,L,K,L)
        def prodall(vals):
            y=1
            for x in vals:y*=x
            return y
        sim=prodall(expcoef(x,S) for x,S in zip(p,sets))
        ordavg=Q(sum(prodall(coeff(x,S,o) for x,S in zip(p,sets)) for o in perm),len(perm))
        assert sim==ordavg;tests+=1
    print('actual Fourier scalar terms',len(f),len(g),'Poisson coefficients checked',len(z),'ordered-vs-common-flow assignments',tests,'regular proper subset types',len(branches),'fixed marked total',H)
if __name__=='__main__':main()

