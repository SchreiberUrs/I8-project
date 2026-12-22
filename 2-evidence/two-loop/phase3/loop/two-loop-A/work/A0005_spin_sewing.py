"""Explicit six-oscillator Grassmann contraction for each of the four flavor pairs."""
from itertools import combinations,product
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json
from A0005_seven_cut import wedge,det
from A0005_triple_cut import pair

def sign(a,b):
    return (-1)**sum((b&((1<<i)-1)).bit_count() for i in range(a.bit_length()) if a>>i&1)

def tree(legs,branch,right):
    factors=[]
    for flavour in range(2):
        terms={}
        for i,j in combinations(range(5),2):
            inds=(i,j)
            c=det(legs[i][branch],legs[j][branch])
            if branch:
                missing=sum(1<<k for k in inds)
                c*=sign(missing,31^missing)
                inds=tuple(k for k in range(5) if k not in inds)
            m=sum(1<<(2*k+flavour) for k in inds)
            terms[m]=c
        factors.append(terms)
    ext=10 if right else 5
    poly=wedge(*factors)
    return {m>>4:c for m,c in poly.items() if m&15==ext}

def rotate(p,c,s):
    out=p.copy()
    for l in range(3):
        h=3<<(2*l)
        temp={}
        for m,v in out.items():
            if m&h in (0,h):
                temp[m]=temp.get(m,0)+c*v
                temp[m^h]=temp.get(m^h,0)+(s if not m&h else -s)*v
            else:
                temp[m]=temp.get(m,0)+v
        out=temp
    return out

def run(nums,c,s):
    a,b,x,y,z,w=nums
    pts=[(1,0),(0,1),(a,b)]
    S=(1+a*a,a*b,a*b,1+b*b)
    left=list(pair(S,x,y,1))+[(tuple(-e for e in v),v) for v in pts]
    right=list(pair(S,z,w,-1))+[(v,v) for v in pts]
    inv=sum(det(i,j)**2 for i,j in combinations(pts,2))
    result=[]
    for i,j in product(range(2),repeat=2):
        lp,rp=tree(left,i,False),tree(right,j,True)
        actual=wedge(lp,rotate(rp,c,s)).get(63,0)
        expected=inv*det(left[0][i],left[1][i])*det(right[0][j],right[1][j])*(s if i==j else c)
        assert actual**4==expected**4
        result.append([i,j,len(lp),len(rp),str(actual)])
    return result
def main():
    result=[run((2,3,1,-2,4,-1),c,s) for c,s in [(F(1),F(0)),(F(3,5),F(4,5)),(F(0),F(1))]]
    print(json.dumps(dict(script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                          chirality_sewings=result),indent=2))
if __name__=='__main__':
    main()
