"""Torus weights on the regular three-dimensional potential slice with one marked G factor."""
from itertools import product
from collections import defaultdict
from math import comb
VAR=sorted((w for w in product(range(8),repeat=3) if 2<=sum(w)<=7),key=lambda w:(sum(w),w))
def run():
    m={(0,0,0,0):1}
    for a,b,c in VAR:
        D=a+b+c-1;new=defaultdict(int)
        for (n,d,e,f),v in m.items():
            for k in range(min(8-n,(12-d)//D)+1):
                if max(e+k*b,f+k*c)>7:break
                new[n+k,d+k*D,e+k*b,f+k*c]+=v
        m=new
    print('free positive jets per potential',len(VAR),'weight monomials',sum(m.get((n,13-a-b-c,7-b,7-c),0) for a,b,c in VAR for n in range(9)))
def irreps():
    import numpy as np
    from itertools import permutations
    W=np.zeros((9,11,11,11),dtype=object);W[0,0,0,0]=1
    for a,b,c in product(range(8),repeat=3):
        if not 1<=a+b+c<=7:continue
        for n in range(1,9):W[n,a:,b:,c:]+=W[n-1,:11-a,:11-b,:11-c]
    out=[]
    for d in range(1,8):
        L=(7,7,7-d);S=(2,1,0);m=0
        for t in permutations(S):
            w=tuple(a+b-c for a,b,c in zip(L,S,t));sign=(-1)**sum(x<y for i,x in enumerate(t) for y in t[i+1:])
            if min(w)>=0:m+=sign*W[(8,)+w]
        out.append(m)
    print('GL3 multiplicities by G derivative order',out,'total',sum(out))
if __name__=='__main__':run();irreps()



