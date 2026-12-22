"""Independent Jacobi-Trudi trace average of both Bose section spaces and
Weyl enumeration of the strict-quadric predecessor rows. Integer arithmetic.
"""
from itertools import product
from math import factorial,prod
from collections import Counter
from fractions import Fraction
from physical_gravitino_cut import fmpz_mat
import json
def parts(n,cap=None):
    if not n:yield ();return
    for i in range(min(n,cap or n),0,-1):
        for p in parts(n-i,i):yield (i,)+p
def avg(n,shape,sign):
    vals=[];total=Fraction(0)
    for typ in parts(n):
        upto=max(shape)+len(shape);h=[1]+[0]*upto
        for i in typ:
            for j in range(i,upto+1):h[j]+=h[j-i]
        h=[v-(h[j-1] if j else 0) for j,v in enumerate(h)]
        mat=[[h[s-i+j] if s-i+j>=0 else 0 for j in range(len(shape))] for i,s in enumerate(shape)]
        tr=int(fmpz_mat(mat).det())
        z=prod(i**v*factorial(v) for i,v in Counter(typ).items())
        total+=Fraction(tr*((-1)**(n-len(typ)) if sign else 1),z);vals.append([typ,tr])
    assert total.denominator==1
    return dict(dimension=int(total),traces=vals)
def fibre(d):
    lam=(2,2,1,1)+(0,)*(d-4)
    return int(prod(Fraction(lam[i]-lam[j]+j-i,j-i) for i in range(d) for j in range(i+1,d)))
def slots(m,e,h,t):
    N=e+3*t//2-m
    assert N>0
    out=[]
    for sign in product((1,-1),repeat=3):
        mu=sorted([s*a for s,a in zip(sign,(5,3,1))],reverse=True)
        length=sum(i<0 for i in mu)+sum(i+j<0 for k,i in enumerate(mu) for j in mu[k+1:])
        if 2*(e-m+3*h-3*length)!=sum(mu)-9:continue
        p=t-m+length-h;twist=t-2*m-2*p
        lam=tuple((a-b-twist)//2 for a,b in zip(mu,(5,3,1)))
        out.append(dict(mu=mu,N=N,bott_degree=length,exterior_degree=p,partition=lam,
               admissible=(0<=p<=min(N-1,3*m-1) and min(lam)>=0 and sum(lam)==N)))
    return out
def main():
    seven=avg(7,(8,8,1,1),False);seven_twisted=avg(7,(9,9,2,2,1,1),True);eight=avg(8,(10,10,2,2,1,1),True)
    assert seven['dimension']==seven_twisted['dimension']==41 and eight['dimension']==877
    assert (fibre(4),fibre(5))==(6,45)
    sectors=[(4,10,1,0),(4,13,-1,-2),(5,8,2,2),(5,11,0,0)]
    data=[slots(*u) for u in sectors]
    assert [[x['exterior_degree'] for x in row] for row in data]==[[1],[-1],[1],[-1]]
    assert [sum(x['admissible'] for x in row) for row in data]==[1,0,1,0]
    print(json.dumps(dict(fibres=[6,45],seven=seven,seven_oriented=seven_twisted,eight=eight,
          sectors=sectors,weyl_rows=data),indent=2))
if __name__=='__main__':main()
