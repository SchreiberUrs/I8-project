# Independent check: dim (Sym^4 Lambda^4 C^11)^{SO(11)} via weight multiplicities and
# the Weyl alternating sum n_0 = sum_{w in W(B5)} eps(w) m(rho - w rho)  (doubled coords).
import itertools, numpy as np
from collections import Counter
r=5
Vw=[tuple((1 if k==i else 0) for k in range(r)) for i in range(r)]
Vw+= [tuple((-1 if k==i else 0) for k in range(r)) for i in range(r)] + [tuple([0]*r)]
L4=Counter()
for S in itertools.combinations(range(11),4):
    L4[tuple(sum(Vw[s][k] for s in S) for k in range(r))]+=1
assert sum(L4.values())==330
R=4; N=2*R+1
def arr(ch, scale=1):
    A=np.zeros((N,)*r,dtype=np.int64)
    for wt,m in ch.items():
        A[tuple(scale*x+R for x in wt)]+=m
    return A
def conv(A,ch):  # multiply array-character A by dict-character ch (weights small)
    B=np.zeros_like(A)
    for wt,m in ch.items():
        sl_src=[];sl_dst=[]
        for x in wt:
            if x>=0: sl_src.append(slice(0,N-x)); sl_dst.append(slice(x,N))
            else: sl_src.append(slice(-x,N)); sl_dst.append(slice(0,N+x))
        B[tuple(sl_dst)]+=m*A[tuple(sl_src)]
    return B
def adams(ch,k): return Counter({tuple(k*x for x in wt):m for wt,m in ch.items()})
p1=L4; p2=adams(L4,2); p3=adams(L4,3); p4=adams(L4,4)
one=np.zeros((N,)*r,dtype=np.int64); one[(R,)*r]=1
p1_2=conv(conv(one,p1),p1)
t1=conv(conv(p1_2,p1),p1)
t2=6*conv(p1_2,p2)
t3=3*conv(conv(one,p2),p2)
t4=8*conv(conv(one,p1),p3)
t5=6*arr(p4)
S4=t1+t2+t3+t4+t5
assert (S4%24==0).all(); S4//=24
import math
assert S4.sum()==math.comb(330+3,4)
# Weyl group of B5: signed permutations; doubled rho = (9,7,5,3,1)
rho2=(9,7,5,3,1)
def perm_sign(p):
    s=1; p=list(p)
    for i in range(len(p)):
        for j in range(i+1,len(p)):
            if p[i]>p[j]: s=-s
    return s
n0=0
for p in itertools.permutations(range(r)):
    sp=perm_sign(p)
    for signs in itertools.product((1,-1),repeat=r):
        wr=[signs[i]*rho2[p[i]] for i in range(r)]
        d=[(rho2[i]-wr[i]) for i in range(r)]
        if any(x%2 for x in d): continue
        d=[x//2 for x in d]
        if any(abs(x)>R for x in d): continue
        eps=sp*(-1)**signs.count(-1)
        n0+=eps*int(S4[tuple(x+R for x in d)])
print("dim Sym^4(Lambda^4 C^11)^SO(11) =",n0)
# sanity: invariants in Sym^2 Lambda^4 should be 1
S2=(conv(conv(one,p1),p1)+arr(p2))//2
n2=0
for p in itertools.permutations(range(r)):
    sp=perm_sign(p)
    for signs in itertools.product((1,-1),repeat=r):
        d=[(rho2[i]-signs[i]*rho2[p[i]]) for i in range(r)]
        if any(x%2 for x in d): continue
        d=[x//2 for x in d]
        if any(abs(x)>R for x in d): continue
        n2+=sp*(-1)**signs.count(-1)*int(S2[tuple(x+R for x in d)])
print("dim Sym^2(Lambda^4)^SO(11) =",n2)
