"""Intrinsic three-dimensional Ward-section ceiling on the isotropic two-plane Grassmannian."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations,product
from math import comb,factorial,prod
from random import Random
from time import perf_counter
import json
import physical_gravitino_cut
from flint import fmpz_mat,nmod_mat
from A0020_fourdim import parts,zc
from A0019_primitive_price import load
from A0013_angular_transfer import controls
P=1000000007
def partitions_box(s,w):
    def gen(left,cap,x):
        yield x
        if left:
            for j in range(1,cap+1):yield from gen(left-1,j,x+(j,))
    return list(gen(s,w,()))
def schur(shape,h,orth,p):
    if not shape:return 1
    def v(i):return h[i] if i>=0 else 0
    mat=[[v(a-i+j)-(v(a-i-j-2) if orth else 0) for j in range(len(shape))] for i,a in enumerate(shape)]
    return int(nmod_mat(mat,p).det()) if p else int(fmpz_mat(mat).det())
def hroots(roots,b,p):
    z=[1]+[0]*b
    for x in roots:
        for j in range(1,b+1):z[j]=(z[j]+x*z[j-1])%p
    return z
@cache
def hs_signed(a,b,d):
    z=[1]+[0]*d
    for q,sg in [(x,1) for x in a]+[(x,-1) for x in b]:
        for j in range(q,d+1):z[j]+=sg*z[j-q]
    return z
@cache
def signed_conjugacy(n):
    out=[];order=2**n*factorial(n)
    for x in range(n+1):
        for a in parts(x):
            for b in parts(n-x):
                den=2**(len(a)+len(b))*zc(a)*zc(b)
                assert order%den==0;out.append((a,b,order//den))
    assert sum(v for a,b,v in out)==order
    return out
@cache
def crossed(n,sh):
    order=2**n*factorial(n);d=sh[0]+len(sh)+1 if sh else 0
    t=sum(w*schur(sh,hs_signed(a,b,d),True,0) for a,b,w in signed_conjugacy(n))
    assert t>=0 and not t%order,(n,sh,t);return t//order
def character_pairs(s,eme):
    def tr(sh):return tuple(sum(q>j for q in sh) for j in range(4))
    box=partitions_box(s,4);key={tr(q):q for q in box}
    pairs=[]
    for ga,a in key.items():
        left=eme-2*sum(a)
        if left%4:continue
        gb=tuple(j+left//4 for j in ga)
        if gb in key:pairs.append((a,key[gb]))
    return pairs
def dimension(sh,s):
    if not s:return 1
    a=sh+(0,)*(s-len(sh));z=prod(Q(a[i]-a[j]+j-i,j-i) for j in range(s) for i in range(j));assert z.denominator==1
    return int(z)
def solve(n):
    controls();s=n-4;eme=4*s;pairs=character_pairs(s,eme)
    exactdim=sum(dimension(a,s)*dimension(b,s) for a,b in pairs)
    if not s:
        return dict(normal_rank=0,paired_Young_factors=1,fibre_dimension=1,fibre_branches=[[[],1,crossed(n,(12,12))]],label_branches=1,total=crossed(n,(12,12)))
    candidates=sorted(v for v in partitions_box(s,8) if sum(v)<=eme and sum(v)%2==eme%2 and len(v)+sum(a>=2 for a in v)<=s)
    count=len(candidates);rng=Random(2200+n)
    # Each actual branching multiplicity is bounded by the full known representation dimension.
    # Recover it with characteristic-zero uniqueness after enough coprime residue fields.
    def one(p):
        M=[];y=[];needed=set(a for pair in pairs for a in pair)
        for j in range(3*count+8):
            flip=j%2 and s%2==0
            eig=[1,-1] if flip else ([1] if s%2 else [])
            while len(eig)<s:
                e=rng.randrange(2,p-1);eig.extend([e,pow(e,-1,p)])
            h=hroots(eig,8+s+1,p);S={a:schur(a,h,False,p) for a in needed}
            M.append([schur(a,h,True,p) for a in candidates]);y.append(sum(S[a]*S[b] for a,b in pairs)%p)
        A=nmod_mat(M,p);b=nmod_mat([[z] for z in y],p)
        RR,r=A.transpose().rref();assert r==count,(s,r,count)
        piv=[next(j for j in range(RR.ncols()) if RR[i,j]) for i in range(r)]
        C=nmod_mat([M[i] for i in piv],p).solve(nmod_mat([[y[i]] for i in piv],p))
        assert A*C==b
        return [int(C[i,0]) for i in range(count)]
    vals=[0]*count;mod=1;tested=[]
    for p in (1000000007,1000000009,998244353,1004535809):
        ts=one(p);tested.append(p)
        vals=[a+mod*((v-a)*pow(mod,-1,p)%p) for a,v in zip(vals,ts)];mod*=p
        if mod>exactdim:break
    assert all(0<=v<=exactdim for v in vals) and mod>exactdim
    test=one(1000003);assert all(z%1000003==w for z,w in zip(vals,test))
    # Orthogonal Jacobi--Trudi at the identity independently checks the conserved dimension.
    h=[comb(s+i-1,i) for i in range(8+s+2)]
    assert sum(v*schur(a,h,True,0) for v,a in zip(vals,candidates))==exactdim
    rows=[[list(a),v,crossed(n,(12,12)+a)] for v,a in zip(vals,candidates) if v]
    return dict(normal_rank=s,paired_Young_factors=len(pairs),fibre_dimension=exactdim,fibre_branches=rows,label_branches=len(rows),
        reconstruction_moduli=tested,extra_check=1000003,total=sum(v*t for a,v,t in rows))
def main():
    st=perf_counter();src=load('A0022-rank-three-syzygies');old=load('A0020-closed-caps');rows={n:solve(n) for n in range(4,10)}
    assert rows[4]['total']==2,rows[4]
    cap={n:min(old['absolute_closed_caps'][str(n)],r['total']+src['pure_rank_three_vanishing'][str(n)]) for n,r in rows.items()}
    print(json.dumps(dict(rows=rows,orthogonal_totals={n:r['total'] for n,r in rows.items()},new_absolute_ceilings=cap,
        old_absolute_ceilings=old['absolute_closed_caps'],new_total=1+sum(cap.values()),old_total=old['lower'],seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

