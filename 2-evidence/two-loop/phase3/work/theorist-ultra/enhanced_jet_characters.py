"""GL4 multiplicities of the eight scalar jets on one fixed two-plane paired into det^7."""
from itertools import permutations,product
import numpy as np
def character():
    L=11;z=np.zeros((9,L,L,L,L),np.int64);z[0,0,0,0,0]=1
    for weight in product(range(8),repeat=4):
        if not (1<=sum(weight)<=7):continue
        src=tuple(slice(0,L-w) for w in weight);dst=tuple(slice(w,L) for w in weight)
        for k in range(1,9):z[(k,*dst)]+=z[(k-1,*src)]
    return z[8]
def mult(z,w):
    delta=(3,2,1,0);c=0
    for a in permutations(delta):
        ix=tuple(x+y-v for x,y,v in zip(w,delta,a))
        if min(ix)>=0:c+=(-1)**sum(i<j for k,i in enumerate(a) for j in a[k+1:])*int(z[ix])
    return c
if __name__=='__main__':
    z=character();total=0
    for a in range(8):
        for b in range(a+1):
            mu=(a,b,0,0);lam=tuple(7-v for v in mu[::-1])
            m=mult(z,mu);n=mult(z,lam)
            if m*n:print(mu[:2],m,lam,n,'paired multiplicity',m*n);total+=m*n
    print('all one-two-plane covariance multiplicities',total)

