"""Exact evaluation matrix of the four longitudinal Bose coefficients
on the flags used for the 3210 source. A hard permutation acts on the
coordinates of a soft dotted spinor in the fixed three-hard frame."""
from A0010_rank_batch import FLAGS
from fractions import Fraction as Q
from itertools import product,permutations
from math import comb,prod
import json
from A0006_benchmark import controls

def powlin(a,b,e):return [comb(e,j)*a**j*b**(e-j) for j in range(e+1)]
def prodpoly(a,b):return [sum(a[i]*b[k-i] for i in range(len(a)) if 0<=k-i<len(b)) for k in range(len(a)+len(b)-1)]
def rref(M):
    m=[[Q(x) for x in v] for v in M];p=[];det=Q(1)
    for col in range(len(m[0])):
        k=len(p)
        if k==len(m):break
        idx=next((i for i in range(k,len(m)) if m[i][col]),None)
        if idx is None:continue
        if k!=idx:m[idx],m[k]=m[k],m[idx];det=-det
        d=m[k][col];det*=d;m[k]=[x/d for x in m[k]]
        for i in range(len(m)):
            if k!=i:m[i]=[x-m[i][col]*y for x,y in zip(m[i],m[k])]
        p.append(col)
    return p,det
def main():
    controls();hard=[(1,0),(0,1),(-1,-1)];ds=(3,0,1,2)
    exps=list(product(*(range(d+1) for d in ds)));polys=[]
    for mon in exps:
        ch=[]
        for f in permutations(hard):
            a,c=f[0];b,d=f[1]
            ch.append([prodpoly(powlin(a,b,e),powlin(c,d,D-e)) for e,D in zip(mon,ds)])
        polys.append([sum(prod(u[k] for u,k in zip(s,other)) for s in ch) for other in exps])
    piv,_=rref(zip(*polys));assert len(piv)==4
    ev=[]
    for flag in FLAGS:
        at=[prod(x**e*y**(d-e) for (x,y),e,d in zip(flag,mon,ds)) for mon in exps]
        ev.append([sum(x*y for x,y in zip(at,polys[i])) for i in piv])
    p,det=rref(ev);assert len(p)==4
    return dict(degrees=ds,reynolds_seed_exponents=[exps[i] for i in piv],hard_S3_order=6,flags=FLAGS,matrix=ev,determinant=str(det),prime_test=int(det)%65537)
if __name__=='__main__':print(json.dumps(main(),indent=2))

