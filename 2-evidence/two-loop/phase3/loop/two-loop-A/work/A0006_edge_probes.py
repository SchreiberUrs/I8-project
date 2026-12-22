"""Seven explicit Cartesian component observations on the Bott-edge Schur tensors.
Generate genuine Spin7-invariant tensors from real octonionic Clifford matrices
and apply the two specified Young symmetrizers before testing components.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import permutations,product
from random import Random
import json
from A0006_benchmark import controls

I=tuple(range(4));perms=list(permutations(I))
def sgn(p):return (-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])
def groups(rows):
    z=[]
    for P in product(*(permutations(r) for r in rows)):
        p=list(I)
        for r,q in zip(rows,P):
            for i,v in zip(r,q):p[i]=v
        z.append(tuple(p))
    return z
@cache
def young(shape):
    rows=[];k=0
    for s in shape:rows.append(tuple(range(k,k+s)));k+=s
    cols=[tuple(r[j] for r in rows if len(r)>j) for j in range(shape[0])]
    return [(tuple(r[c[i]] for i in I),sgn(c)) for r in groups(rows) for c in groups(cols)]
@cache
def signed(shape,X):
    v=Counter()
    for p,s in young(shape):v[tuple(X[j] for j in p)]+=s
    return [(k,c) for k,c in v.items() if c]
triples=((1,2,3),(1,4,5),(1,7,6),(2,4,6),(2,5,7),(3,4,7),(3,6,5))
@cache
def gamma(v,s):
    if s==0:return v,1
    if v==s:return 0,-1
    for a,b,c in triples:
        for i,j,k in ((a,b,c),(b,c,a),(c,a,b)):
            if (i,j)==(v,s):return k,1
            if (j,i)==(v,s):return k,-1
    raise AssertionError
@cache
def bil(i,j,V):
    f=1
    for v in reversed(V):
        j,c=gamma(v,j);f*=c
    return f if i==j else 0
def test(sh,mu,vec,spin,spec):
    a,b,S,P,extra=spec;out=0
    for X,v in signed(mu,vec):
        word=tuple(X[j] for j in P);left=word[:a];right=word[a:]
        for Y,c in signed(sh,spin):
            t,u,m,n=(Y[j] for j in S)
            if not extra:out+=c*v*bil(t,u,left)*bil(m,n,right)
            else:out+=c*v*sum(bil(t,u,left+(j,))*bil(m,n,(j,)+right) for j in range(1,8))
    return out
def rank(mat):
    A=[list(map(Q,r)) for r in mat];d=0
    if not A:return 0
    for j in range(len(A[0])):
        k=next((i for i in range(d,len(A)) if A[i][j]),None)
        if k is None:continue
        A[k],A[d]=A[d],A[k];q=A[d][j]
        for i in range(d+1,len(A)):
            s=A[i][j]/q
            A[i]=[x-s*y for x,y in zip(A[i],A[d])]
        d+=1
    return d
def det(M):
    from math import prod
    return sum(sgn(p)*prod(M[i][p[i]] for i in range(len(p))) for p in permutations(range(len(M))))
def main():
    controls()
    for a,b,j in product(range(1,8),range(1,8),range(8)):
        A,x=gamma(b,j);B,y=gamma(a,j);c,z=gamma(a,A);d,w=gamma(b,B)
        assert c==d and x*z+y*w==(-2 if a==b else 0)
    rng=Random(81621);out=[]
    for sh,mu,dim in [((2,1,1),(2,1,1),3),((2,2),(2,2),3),((2,2),(1,1,1,1),1)]:
        probes=[]
        for _ in range(1500):
            v=tuple(rng.randrange(1,8) for i in I);s=[rng.randrange(8) for i in range(3)]
            s.append(v[0]^v[1]^v[2]^v[3]^s[0]^s[1]^s[2]);s=tuple(s)
            if signed(mu,v) and signed(sh,s):probes.append((v,s))
            if len(probes)==75:break
        cand=[(k,0,S,P,e) for k in (0,1,2,3,4) for S in ((0,1,2,3),(0,2,1,3),(0,3,1,2))
              for P in perms for e in (0,1)]
        rng.shuffle(cand);cols=[];chosen=[]
        for spec in cand:
            col=[test(sh,mu,*r,spec) for r in probes]
            if rank([*cols,col])>len(cols):cols.append(col);chosen.append(spec)
            if len(cols)==dim:break
        assert len(cols)==dim
        rows=[];keep=[]
        for i,p in enumerate(probes):
            col=[c[i] for c in cols]
            if rank([*rows,col])>len(rows):rows.append(col);keep.append(p)
            if len(keep)==dim:break
        val=det(rows);assert val
        out.append(dict(spin_shape=sh,vector_shape=mu,probes=keep,clifford_columns=chosen,
                    integer_minor=rows,determinant=val,
                    distinct_raw_terms=[len(signed(sh,s))*len(signed(mu,v)) for v,s in keep]))
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()

