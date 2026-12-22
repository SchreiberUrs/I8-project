"""Independent check of B4 five-field count (NOTE-B-0004-2): S5-invariant polynomials on the
5-dim space of massless five-point Mandelstams (s_ij mod sum_j s_ij=0), by Molien's formula,
truncated power series with exact Fractions."""
import itertools
from fractions import Fraction
N=12
def mul(a,b):
    c=[0]*N
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b[:N-i]): c[i+j]+=x*y
    return c
def inv_one_minus(L):  # 1/(1-t^L)
    return [1 if d%L==0 else 0 for d in range(N)]
def one_minus(L):
    a=[0]*N; a[0]=1
    if L<N: a[L]-=1
    return a
def cycles(elems, act):
    seen=set(); out=[]
    for x in elems:
        if x in seen: continue
        L=0;y=x
        while y not in seen: seen.add(y); y=act(y); L+=1
        out.append(L)
    return out
pairs=list(itertools.combinations(range(5),2))
tot=[Fraction(0)]*N
perms=list(itertools.permutations(range(5)))
for g in perms:
    s=[1]+[0]*(N-1)
    for L in cycles(pairs, lambda p:tuple(sorted((g[p[0]],g[p[1]])))): s=mul(s,inv_one_minus(L))
    for L in cycles(range(5), lambda i:g[i]): s=mul(s,one_minus(L))
    tot=[a+b for a,b in zip(tot,s)]
cnt=[x/len(perms) for x in tot]
print("S5 Molien counts (Mandelstam degree) 0..%d:"%(N-1), [str(x) for x in cnt])
print("degree 6 minus det(G4)*degree-2 :", cnt[6]-cnt[2])
