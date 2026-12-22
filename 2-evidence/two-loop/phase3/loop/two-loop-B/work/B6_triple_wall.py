"""Power bounds for GX 4+5 common-contour walls of the degree-32 ordinary row."""
from itertools import combinations,permutations
from collections import Counter
from functools import cache
from pathlib import Path
import json
from B5_soft_tate_weights import nmod_mat
from flint import fmpq_poly as Poly
import numpy as np
from B6_ordinary_check import decode
from B6_central3321 import FLAGS,XI
INF=10000
class R:
    def __init__(self,a,b=1):
        if isinstance(a,R):self.a=a.a;self.b=a.b;return
        a=Poly(a) if not isinstance(a,Poly) else a;b=Poly(b) if not isinstance(b,Poly) else b
        assert b
        d=a.gcd(b);self.a=a//d;self.b=b//d
    def __add__(self,y):
        y=R(y);return R(self.a*y.b+self.b*y.a,self.b*y.b)
    __radd__=__add__
    def __neg__(self):return R(-self.a,self.b)
    def __sub__(self,v):return self+-R(v)
    def __rsub__(self,v):return R(v)+-self
    def __mul__(self,y):
        y=R(y);return R(self.a*y.a,self.b*y.b)
    __rmul__=__mul__
    def __truediv__(self,y):
        y=R(y);return R(self.a*y.b,self.b*y.a)
    def __bool__(self):return bool(self.a)
    def val(self):
        def v(p):return next(i for i in range(p.degree()+1) if p[i])
        return v(self.a)-v(self.b) if self.a else INF
def det(x,y):return x[0]*y[1]-x[1]*y[0]
def chart(A,j,flag=0):
    tau=R(Poly([0,1]));scl=(2,3,5,7);rs=FLAGS[flag];xi=XI
    def spin(z):
        t=[z if k==j-3 else m*tau for k,m in enumerate(scl)];ell=[(v,1) for v in xi]
        l=[[R(int(y==0))-sum(t[k]*rs[k][i]*ell[k][y] for k in range(4)) for y in range(2)] for i in range(2)]+[[R(1),R(0)]]+[[R(a),R(1)] for a in xi]
        r=[list(map(R,q)) for q in [(1,0),(0,1),(-1,-1)]]+[[t[k]*v for v in rr] for k,rr in enumerate(rs)]
        return l,r
    def mat(l,r):return [[sum(l[k][a]*r[k][b] for k in A) for b in range(2)] for a in range(2)]
    q0=mat(*spin(R(0)));q1=mat(*spin(R(1)))
    m=det(*q0);der=det(*q1)-m
    if not der or not m:return None
    rho=-m/der
    if rho.val()!=1:return None
    l,r=spin(rho);q=mat(l,r);assert not det(*q)
    _,a,b=min((q[a][b].val(),a,b) for a in range(2) for b in range(2))
    l+=[[q[i][b]/q[a][b] for i in range(2)]];r+=[q[a]]
    return [[det(l[i],l[k]).val() for k in range(8)] for i in range(8)],[[det(r[i],r[k]).val() for k in range(8)] for i in range(8)],1+der.val()
def structure(A):
    hard=[i for i in A if i<3];a=len(hard);hp=hard[0] if a==1 else next((i for i in range(3) if i not in hard),None) if a==2 else None
    soft=set(range(3,7))|({7} if hp is None else set())
    def ld(i,k):return int(i not in soft and k not in soft)
    def rd(i,k):return int(i in soft)+int(k in soft)+int(hp is not None and {i,k}=={hp,7})
    return [[ld(i,k) for k in range(8)] for i in range(8)],[[rd(i,k) for k in range(8)] for i in range(8)],2 if hp is None else 1
def superfactor(A,D,prof):
    ans=0
    for k,d in enumerate(prof,3):
        if not d:continue
        h={0,1,k};aa=sorted(h&set(A));bb=sorted(h-set(A))
        if len(aa) not in (1,2):return INF
        sm,big=(aa,bb) if len(aa)==1 else (bb,aa)
        ans+=d*(D[sm[0]][7]+D[big[0]][big[1]])
    return ans
def subbound(A,L,D,upper):
    four=tuple(A)+(7,);five=tuple(k for k in range(7) if k not in A)+(7,)
    m=[[L[i][j]+D[i][j] for j in range(8)] for i in range(8)]
    # All three equal complementary 4-body invariant masses may be used.
    s4=[]
    for i,j in combinations(four,2):
        k,n=[z for z in four if z not in (i,j)];s4.append(max(m[i][j],m[k][n]))
    v4=max(4*(L[i][j]-upper[k][n]) for i,j in combinations(four,2) for k,n in [tuple(z for z in four if z not in (i,j))])
    st4=sum(s4)//2
    # The scalar f5 is symmetric. Every permutation offers a separate
    # denominator bound for the same scalar. Numerators use only universal valuations.
    f1=f2=-INF
    for per in permutations(five):
        def s(i,j):return m[per[i]][per[j]]
        def pt(seq):return -sum(upper[per[i]][per[j]] for i,j in zip(seq,seq[1:]+seq[:1]))
        def entries(seq):
            a,b,c,d,e=seq;x,y,z,u,v=[s(i,j) for i,j in zip(seq,seq[1:]+seq[:1])]
            return min(z+min(x+min(x,y,z),z+u,2*u),x+v+min(x,v)),s(a,c)+s(b,d)+min(x,y,z,u,v)
        a,b=entries((0,1,2,3,4));d,c=entries((0,2,1,3,4))
        M=[[a,b],[c,d]];S=[[s(0,1)+min(s(0,2),s(1,2)),s(0,1)+s(0,2)],[s(0,1)+s(0,2),s(0,2)+min(s(0,1),s(1,2))]]
        left=[pt(q) for q in ((0,1,2,4,3),(0,2,1,4,3))];right=[pt(q) for q in ((0,1,2,3,4),(0,2,1,3,4))]
        h=min(left[i]+S[i][j]+right[j] for i in range(2) for j in range(2))
        g=min(left[i]+S[i][k]+M[k][j]+right[j] for i in range(2) for j in range(2) for k in range(2))
        f1=max(f1,g);f2=max(f2,min(g+3*min(s(i,j) for i,j in combinations(range(5),2)),h+min(a+d,b+c)))
    return v4+min(f2,st4+f1)
def profiles(r,c):
    W=Path(__file__).parent;raw=np.load(W/f'B6-3321-r{r}-c{c}.npy');out=set()
    if len(raw):
        keys=raw[:,0];deg=np.array([1,0,2,1],dtype=np.int64)
        mat=np.stack([8-sum(deg[(keys>>(8*f+2*j))&3] for f in range(4)) for j in range(4)],axis=1)
        out.update(tuple(map(int,q)) for q in np.unique(mat,axis=0))
    return out
def main():
    prof={k:set() for k in range(3,7)}
    for r in range(2):
        for c in range(6):
            ps=profiles(r,c)
            for k in ([3] if c<2 else [c+2] if c<5 else [4,5,6]):prof[k].update(ps)
    rows=[];small=[]
    for A in combinations(range(7),3):
        L,D,order=structure(A)
        for j in range(3,7):
            ch=chart(A,j)
            if ch is None:continue
            l,d,m=ch
            # A single nonzero generic sample bounds the valuation of a
            # denominator from above. The listed lower bounds hold as identities.
            assert all(l[i][k]>=L[i][k] and d[i][k]>=D[i][k] for i,k in combinations(range(8),2))
            assert m==order
            f=subbound(A,L,D,d);vv=[(f+superfactor(A,D,p)-m,p) for p in prof[j]]
            v,p=min(vv);rows.append((A,j,v))
            if v<=3:small.append((A,j,v,p))
    print('profile counts',list(map(len,prof.values())),'walls',len(rows),'degree bounds',Counter(min(v,9) for a,j,v in rows),'unresolved',len(small),'examples',small[:12],flush=True)
    (Path(__file__).parent/'B6-3321-triple-wall.json').write_text(json.dumps(dict(tested=rows,remaining=small),separators=(',',':'))+'\n')
if __name__=='__main__':main()


