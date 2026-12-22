"""Necessary supported windows on OGr(5,11) after the five total-momentum tests."""
from itertools import product
from collections import Counter

def kostant():
    rho=(9,7,5,3,1)
    for s in product((1,-1),repeat=5):
        mu=sorted((a*b for a,b in zip(s,rho)),reverse=True)
        i=sum(x<0 for x in mu)+sum(a+b<0 for k,a in enumerate(mu) for b in mu[k+1:])
        w=tuple((a-b)//2 for a,b in zip(mu,rho))
        yield i,-sum(w),w

def rows(t=12):
    out=[]
    for i,j,ce in kostant():
        for p,x,y,fb in product(range(6),range(8),range(8),range(8)):
            n=7-x-y
            if not 0<=fb<=n or (p<5 and p<n):continue
            # x origin three-forms, y origin four-forms, fb fermion factors
            twice_r=t-6+p-i-fb
            if twice_r<0 or twice_r%2 or (p<5 and twice_r) or (not n and twice_r):continue
            r=twice_r//2;d=x+2*y
            g=t-10-p-i
            b3=-18-3*g+d-j
            if b3<0 or b3%3:continue
            out.append((i,j,ce,p,x,y,n-fb,fb,r,b3//3))
    return out
if __name__=='__main__':
    for t in (11,12,13):
        data=rows(t)
        print(t,len(data),sorted(Counter(row[3] for row in data).items()), sorted(Counter(row[-1] for row in data).items()))
