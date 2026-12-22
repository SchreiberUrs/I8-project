"""Four-dimensional maximal supergravity trees at off-forward cuts; exact rational BCFW and MHV input."""
from fractions import Fraction as F
from itertools import combinations
from math import prod
from pathlib import Path
from functools import cache
import hashlib,json,sys
from three_cut_susy import mat,add,sq,det,neg,sign
from exceptional_tree_forest import sample

def determinant(M):
    a=[r[:] for r in M];res=F(1)
    for j in range(len(a)):
        k=next((i for i in range(j,len(a)) if a[i][j]),None)
        if k is None:return F(0)
        if j!=k:a[j],a[k]=a[k],a[j];res=-res
        x=a[j][j];res*=x
        for i in range(j+1,len(a)):
            if a[i][j]:
                z=F(a[i][j],x)
                for b in range(j+1,len(a)):a[i][b]-=z*a[j][b]
    return res

def MHV(v,axis):
    n=len(v)
    def b(i,j,c):return det(v[i][c],v[j][c])
    d=(b(0,1,axis)*b(1,2,axis)*b(2,0,axis))**2
    if d==0:return None
    R=lambda i,j:F(b(i,j,1-axis),b(i,j,axis))
    def entry(i,j):
        if i!=j:return R(i,j)
        return -sum(R(i,k)*b(k,0,axis)*b(k,1,axis) for k in range(2,n) if k!=i)/(b(i,0,axis)*b(i,1,axis))
    coeff=determinant([[entry(i,j) for j in range(3,n)] for i in range(3,n)])/d
    form={}
    for i,j in combinations(range(n),2):
        ab=(i,j);keep=ab if axis==0 else tuple(k for k in range(n) if k not in ab)
        form[keep]=b(i,j,axis)*(sign(ab,keep) if axis else 1)
    return coeff,form
def rankone(P):
    i=next(i for i,c in enumerate(P) if c);r,c=divmod(i,2)
    return ((P[c],P[c+2]),(F(P[2*r],P[i]),F(P[2*r+1],P[i])))
def moved(x,y,z):return tuple(a+z*b for a,b in zip(x,y))
def glue(formL,formR,ll,rr,special):
    out={}
    for a,x in formL.items():
        left=tuple(ll[t] for t in a)
        for b,y in formR.items():
            right=tuple(rr[t] for t in b)
            if (special in left)==(special in right):continue
            term=left+right
            # Internal label is greatest in our ordering; integrate out its coefficient on the right.
            coeff=x*y*(-1)**sum(i>j for k,i in enumerate(term) for j in term[k+1:])
            key=tuple(sorted(i for i in term if i!=special))
            out[key]=out.get(key,0)+coeff
    return {key:z for key,z in out.items() if z}
def replace(form,i,j,z):
    # eta_j -> eta_j - z eta_i.
    out=dict(form)
    for key,x in form.items():
        if j in key and i not in key:
            term=tuple(i if a==j else a for a in key)
            dest=tuple(sorted(term))
            sg=(-1)**sum(a>b for h,a in enumerate(term) for b in term[h+1:])
            out[dest]=out.get(dest,0)-z*x*sg
    return {key:x for key,x in out.items() if x}
def trees(v,k,force=False):
    n=len(v)
    if n==3:
        choice=0 if k==2 else 1 if k==1 else None
        if choice is None:return []
        t=MHV(v,choice)
        return [t] if t is not None else []
    if not 2<=k<=n-2:return []
    if not force and k in (2,n-2):return [MHV(v,0 if k==2 else 1)]
    i,j=0,n-1;mid=list(range(1,n-1));ans=[]
    for r in range(1,len(mid)):
        for sub in combinations(mid,r):
            L=(i,)+sub;R=tuple(h for h in range(n) if h not in L)
            P=add(*[mat(v[h]) for h in L])
            dz=mat((v[j][0],v[i][1]));s=sq(P);der=sq(add(P,dz))-s
            if not der or not s:raise ArithmeticError('special BCFW routing')
            z=-F(s,der)
            shifted=v[:];shifted[i]=(moved(v[i][0],v[j][0],z),v[i][1])
            shifted[j]=(v[j][0],moved(v[j][1],v[i][1],-z))
            K=rankone(moved(P,dz,z));vl=[shifted[h] for h in L]+[neg(K)];vr=[shifted[h] for h in R]+[K]
            for kl in range(1,k+1):
                kr=k+1-kl
                for A,f in trees(vl,kl):
                    for B,g in trees(vr,kr):
                        h=replace(glue(f,g,L+(n,),R+(n,),n),i,j,z)
                        if h:ans.append((-A*B/s,h))
    return ans
def guts(n,a,t,perm=None,fixture=sample):
    L,R=fixture(n,a,t)
    rid=list(range(a,n))+[n,n+1,n+2]
    if perm:
        R=[R[i] for i in perm];rid=[rid[i] for i in perm]
    lid=list(range(a))+[n,n+1,n+2]
    ans=F(0);count=0
    for kl in ((2,) if a in (0,1) else (2,3)):
        kr=5-kl
        for A,f in trees(L,kl):
            for B,g in trees(R,kr):
                # A -- external helicity on legs zero and one, the other two positive.
                w=F()
                for I,x in f.items():
                    xs=tuple(lid[i] for i in I)
                    for J,y in g.items():
                        ys=tuple(rid[i] for i in J)
                        if set(xs)&set(ys) or set(xs+ys)!={0,1,n,n+1,n+2}:continue
                        v=xs+ys;w+=x*y*(-1)**sum(i>j for k,i in enumerate(v) for j in v[k+1:])
                ans+=A*B*w**8;count+=1
    return ans,count
def run():
    t=F(int(sys.argv[1])) if len(sys.argv)>1 else F(17)
    a=int(sys.argv[2]) if len(sys.argv)>2 else 0
    L,R=sample(4,a,t)
    for seed in (3,7,11,13,17,23,31,41,47):
        import random
        p=list(range(len(R)));random.Random(seed).shuffle(p)
        try:
            val,num=guts(4,a,t,p);print('seed',seed,'terms',num,'num/den bits',val.numerator.bit_length(),val.denominator.bit_length())
            if t.denominator==1 and t>1:
                P=int(t);print('p value',val.numerator%P,val.denominator%P,
                            val.numerator*pow(val.denominator,-1,P)%P if val.denominator%P else None)
            return
        except (ZeroDivisionError,ArithmeticError,TypeError):continue
    raise RuntimeError('no regular recursion chart')
if __name__=='__main__':run()
