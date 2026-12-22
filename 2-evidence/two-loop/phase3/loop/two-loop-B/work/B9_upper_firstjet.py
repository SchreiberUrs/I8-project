"""Rational first normal solution of the reduced five-plane Ward equations at balanced odd arity.
The local section fixes a complement to the four sum constraints and sets unused primitive entries to zero.
"""
from B8_nine_plane_d9 import W,sha256,json,fmpz_mat,Q
from B8_plane_reconstruct import Mat,eye,fmpq
from functools import cache
from itertools import combinations,permutations
from pathlib import Path
from math import prod
U=tuple(tuple(int(i==j) for j in range(4)) for i in range(4))
def pair(x,y):return sum(u*v for u,v in zip(x,y))
def F(x):return fmpq(x.numerator,x.denominator) if isinstance(x,Q) else fmpq(x)
def mat(rows):return Mat([[F(x) for x in row] for row in rows])
def cols(A,js):return Mat([[A[i,j] for j in js] for i in range(A.nrows())])
def piv(A):
    R,n=A.rref()
    return [next(i for i in range(R.ncols()) if R[j,i]) for j in range(n)]
def vol(a,b,c,d):
    return mat([a,b,c,d]).det()
def sub(v,w,s=1):return tuple(x-s*y for x,y in zip(v,w))
def add(v,w,s=1):return tuple(x+s*y for x,y in zip(v,w))
def vec(v,s):return tuple(s*x for x in v)
E=list(combinations(range(4),2))
class Jet:
    def __init__(self,h,c,scalar,gradient):
        # gradient[l] = derivative of scalar in h_i -> h_i+c_reduced_i*l.
        self.h=h=tuple(tuple(map(F,v)) for v in h);self.c=tuple(map(F,c));self.t=t=F(scalar)
        self.anchors=anchors=piv(mat(h).transpose());assert len(anchors)==4
        l=mat([h[i] for i in anchors]).solve(mat([[c[i]] for i in anchors])).entries()
        cr=[F(c[i])-pair(z,l) for i,z in enumerate(h)];self.cr=tuple(cr)
        self.p=[next(j for j,v in enumerate(z) if v) for z in h]
        self.non=[[j for j in range(4) if j!=p] for p in self.p]
        self.n=[vec(U[p],1/z[p]) for z,p in zip(h,self.p)]
        self.delta=[add(l,n,k) for n,k in zip(self.n,cr)]
        raw=[(i,j) for i,aa in enumerate(self.non) for j in aa];self.raw=raw
        self.sig=mat([sub(U[j],self.n[i],h[i][j]) for i,j in raw]).transpose()
        self.hard=hard=piv(self.sig);free=[i for i in range(len(raw)) if i not in hard]
        self.vindex={v:j for j,v in enumerate(free)}
        A=cols(self.sig,hard);self.A=A
        self.mult=0
        k=len(free);d=len(raw)
        self.L=Mat(k,k)
        self.four=cache(self.four);self.six=cache(self.six)
        if not any(cr):return
        K=Mat(d,k);K0=-A.solve(cols(self.sig,free))
        for j,ix in enumerate(free):
            K[ix,j]=1
            for a,ia in enumerate(hard):K[ia,j]=K0[a,j]
        assert self.sig*K==Mat(4,k)
        wr=mat([[-vol(h[i],U[a],U[b],U[j]) for a,b in E] for i,j in raw])
        assert self.sig*wr==Mat(4,6)
        C=mat([[wr[i,j] for j in range(6)] for i in free])
        # Correct basis for assigning the six hard rows w_B L = t d_B.
        pp=piv(C.transpose());assert len(pp)==6
        complement=[i for i in range(k) if i not in pp]
        R=Mat(k,k)
        for i in range(k):
            for j in range(6):R[i,j]=C[i,j]
        for j,v in enumerate(complement):R[v,6+j]=1
        inv=R.inv()
        Dbr=Mat(6,d)
        for q,(a,b) in enumerate(E):
            for ix,(i,j) in enumerate(raw):
                Dbr[q,ix]=cr[i]*(self.n[i][a]*self.sig[b,ix]-self.n[i][b]*self.sig[a,ix])
        target=t*Dbr*K*R
        L=Mat(k,k)
        for i in range(6):
            for j in range(k):
                L[i,j]=target[i,j];L[j,i]=-target[i,j]
        assert all(L[i,j]==target[i,j] for i in range(6) for j in range(k))
        unknown=list(combinations(range(6,k),2));eq=[];rhs=[]
        for q,u in enumerate(U):
            O=Mat(k,k)
            for x,y in combinations(range(k),2):
                i,j=raw[free[x]];p,r=raw[free[y]]
                if i==p:
                    O[x,y]=vol(h[i],u,U[j],U[r]);O[y,x]=-O[x,y]
            Op=inv*O*inv.transpose()
            tm=Mat(4,4)
            for r,ia in enumerate(hard):
                i,j=raw[ia];xi=tuple(self.sig[v,ia] for v in range(4))
                vel=vec(sub(vec(xi,self.n[i][q]),self.n[i],xi[q]),cr[i])
                for v,x in enumerate(vel):tm[v,r]=x
            z=A.solve(tm)
            expected=-F(gradient[q])+t*(sum(a*b[q] for a,b in zip(cr,self.n))-sum(z[j,j] for j in range(4)))
            rhs.append(expected-sum(Op[i,j]*L[i,j] for i,j in combinations(range(k),2)))
            eq.append([Op[i,j] for i,j in unknown])
        eq=mat(eq);pp=piv(eq);assert len(pp)==4
        value=cols(eq,pp).solve(mat([[x] for x in rhs]))
        for a,j in enumerate(pp):
            q,r=unknown[j];L[q,r]=value[a,0];L[r,q]=-value[a,0]
        self.L=inv.transpose()*L*inv
        assert C.transpose()*self.L==t*Dbr*K
    def four(self,ix):
        return cols(self.sig,ix).det()
    def six(self,ix):
        val=fmpq(0)
        for i,j in combinations(range(6),2):
            x=self.vindex.get(ix[i]);y=self.vindex.get(ix[j])
            if x is None or y is None or not self.L[x,y]:continue
            rem=tuple(a for k,a in enumerate(ix) if k not in (i,j))
            val+=(-1)**(i+j-1)*self.four(rem)*self.L[x,y]
        return val
    def leg(self,i,kind,v,w):
        v=tuple(map(F,v));w=tuple(map(F,w))
        z=self.h[i];ax=self.non[i];d=self.delta[i];offset=3*i
        ans={}
        if kind=='C':
            ans[()]=(F(v[4]),F(w[4])-pair(d,v[:4]))
            for (a,j),(b,k) in combinations(enumerate(ax),2):
                ans[offset+a,offset+b]=vol(z,v[:4],U[j],U[k]),vol(z,w[:4],U[j],U[k])
        else:
            xx=add(w[:4],d,v[4]);assert not pair(z,v[:4]) and not pair(z,xx)
            for a,j in enumerate(ax):ans[(offset+a,)]=(F(v[j]),F(xx[j]))
            nu=vol(z,*(U[j] for j in ax))
            ans[offset,offset+1,offset+2]=-v[4]*nu,-w[4]*nu
        return {k:(v,w) for k,(v,w) in ans.items() if v or w}
    def evaluate(self,data):
        total={(): (fmpq(1),fmpq(0))}
        for i,(kind,v,w) in enumerate(data):
            leg=self.leg(i,kind,v,w);new={}
            for ix,(a,b) in total.items():
                for jy,(c,d) in leg.items():
                    n=len(ix)+len(jy)
                    if n>6 or (n>4 and not a*c):continue
                    new[ix+jy]=a*c,a*d+b*c
            total=new
        base=der=fmpq(0)
        for ix,(a,b) in total.items():
            if len(ix)==4:
                f=self.t*self.four(ix);base+=a*f;der+=b*f
            elif len(ix)==6 and a:
                der+=a*self.six(ix)
        return base,der
