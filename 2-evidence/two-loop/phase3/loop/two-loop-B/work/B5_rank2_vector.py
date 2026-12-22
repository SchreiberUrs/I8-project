"""Exact Spin7-vector canonical hypercohomology windows for the seven-field stabilizer."""
from itertools import permutations,product
from B4_seven_label_bound import partitions
def rows(m,e,h,T,weight=(1,0,0)):
    N=e+3*T//2-m
    if N<=0:return []
    target=tuple(2*w+r for w,r in zip(weight,(5,3,1)))
    ans=[]
    for s in product((-1,1),repeat=3):
        mu=sorted((x*y for x,y in zip(target,s)),reverse=True)
        q=sum(x<0 for x in mu)+sum(mu[i]+mu[j]<0 for i,j in ((0,1),(0,2),(1,2)))
        p=T-m+q-h
        twist=T-2*m-2*p
        vals=[a-r-twist for a,r in zip(mu,(5,3,1))]
        if any(x%2 for x in vals):continue
        lam=tuple(x//2 for x in vals)
        if min(lam)<0 or sorted(lam,reverse=True)!=list(lam) or sum(lam)!=N or not 0<=p<=min(N-1,3*m-1):continue
        ans.append((q,p,lam))
    return ans
def main():
    for T in range(-4,16,2):
        print(T,[rows(4,11,h,T) for h in (0,1,2)])
if __name__=='__main__':main()
