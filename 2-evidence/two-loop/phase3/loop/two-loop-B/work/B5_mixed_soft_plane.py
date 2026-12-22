"""Pure-quadric rows of the mixed hard-plane/soft complex, before higher arrows."""
from fractions import Fraction as F
from math import factorial
from B5_eight_ranktwo_endpoint import dim,partitions,denominator,ext_std,sym_char
from rank_two_scalar_edge import bott_table
from functools import cache

@cache
def coefficient(n,p,lam,d):
    out={}
    pieces=[]
    for q in partitions(n):
        z=tuple(reversed(q))
        a=factorial(n)//denominator(z)*ext_std(z,p)*sym_char(lam,z)
        if a:pieces.append((a,z))
    for nu in partitions(n,parts=d):
        value=sum(a*sym_char(nu,z) for a,z in pieces)
        assert value%factorial(n)==0
        if value:out[nu]=value//factorial(n)
    return out

def central(h,s):
    """Hard complex of positive reduced degree, x/y counting genuine origin types."""
    return [(x,y,i) for x in range(s+1) for y in range(s-x+1)
            for i,delta,mu in bott_table() if delta==6+3*h-x-2*y]

def y_rows():
    rows=[]
    for k in (1,2):
        for p in range(1,9,2):
            a=(p-1)//2
            r=7+a-k;n=r+p
            if k==1:labels=[(a+3,a+2,a+2)]
            else:labels=[(a+2,a+2,a+2),(a+3,a+2,a+1)]
            cs={}
            for lam in labels:
                assert sum(lam)==n
                for nu,mul in coefficient(n,p,lam,3).items():
                    cs[nu]=cs.get(nu,0)+mul
            size=sum(dim(nu,3)*mul for nu,mul in cs.items())
            print('Y','P slots',k,'p',p,'r',r,'rows',len(cs),'multiplicities',sum(cs.values()),'dimension',size,flush=True)
            rows.append((k,p,r,cs,int(size)))
    return rows

def main():
    for s in range(5):
        m=4-s
        # Nonpure K29 components have engineering+P boost at most 3.
        assert all(2+2*m-F(m,2)-F(3*h,2)+3*s<20 for h in (0,1))
        print('soft legs',s,'origin counts and orbital degrees',central(1,s))
    assert central(1,1)==[(0,0,6),(0,1,5)]
    rows=y_rows()
    return rows
if __name__=='__main__':main()
