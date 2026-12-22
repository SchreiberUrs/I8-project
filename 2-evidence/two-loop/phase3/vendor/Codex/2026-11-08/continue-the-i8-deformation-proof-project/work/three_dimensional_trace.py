"""Residual SO16 trace at a three-dimensional span for the six-point SU8 boundary numerator."""
from itertools import combinations,combinations_with_replacement,permutations
from functools import cache
from collections import Counter
from math import prod
from pathlib import Path
import json,numpy as np,sys

root=Path(__file__).resolve().parent
tri=list(combinations(range(6),3));edges=list(combinations(range(6),2))
Ti={v:i for i,v in enumerate(tri)};Ei={v:i for i,v in enumerate(edges)}
sgn=np.array([1,1,1,-1,-1,-1],dtype=np.int64)
def parity(v):return (-1)**sum(x>y for i,x in enumerate(v) for y in v[i+1:])
perms=[]
for p in permutations(range(6)):
    triples=[tuple(p[j] for j in t) for t in tri]
    perms.append(([Ti[tuple(sorted(t))] for t in triples],[parity(t) for t in triples],
                  [Ei[tuple(sorted((p[a],p[b])))] for a,b in edges]))
def configs(t,c,before,left):
    if left==0:
        if not any(c):yield tuple(t)
        return
    for i in range(before,len(tri)):
        ids=tri[i]
        if any(c[k]==0 for k in ids) or any(c[k]==left for k in range(6) if k not in ids):continue
        for k in ids:c[k]-=1
        t.append(i);yield from configs(t,c,i,left-1);t.pop()
        for k in ids:c[k]+=1
def orbits():
    seen=set();out=[];count=0
    for T in configs([], [4]*6,0,8):
        count+=1
        if T in seen:continue
        signs={};group=[]
        for pm,ss,pe in perms:
            k=tuple(sorted(pm[t] for t in T));sg=prod(ss[t] for t in T)
            signs[k]=sg;seen.add(k)
            if k==T:group.append((pe,sg))
        Eseen=set()
        for E in combinations_with_replacement(range(15),2):
            if E in Eseen:continue
            ss={}
            for pe,sg in group:
                y=tuple(sorted(pe[z] for z in E));ss.setdefault(y,set()).add(sg)
            Eseen.update(ss)
            if any(len(x)>1 for x in ss.values()):continue
            out.append((T,E))
    print('labelled regular hypergraphs',count,'nonzero orbit columns',len(out),flush=True)
    return out

P=1009
def gridcols(cols):
    table={};groups=[];mons=[]
    for T,E in cols:
        orb={}
        for pm,ss,pe in perms:
            k=tuple(sorted(pm[t] for t in T))
            if k not in table:table[k]=len(table)
            pair=tuple(sorted(pe[j] for j in E))
            idx=(table[k],*pair);z=prod(ss[t] for t in T)
            assert orb.get(idx,z)==z
            orb[idx]=z
        groups.append(len(mons));mons.extend((*key,sg) for key,sg in orb.items())
    T=np.array(list(table),dtype=np.int16)
    return T,np.array(mons,dtype=np.int32),groups
def frame(A,v,p=P):
    # Rational SO3 rotation from a projective unit quaternion.
    h,a,b,c=map(int,v);z=(h*h+a*a+b*b+c*c)%p
    if not z:return
    mat=np.array([[h*h+a*a-b*b-c*c,2*(a*b-h*c),2*(a*c+h*b)],
        [2*(a*b+h*c),h*h-a*a+b*b-c*c,2*(b*c-h*a)],
        [2*(a*c-h*b),2*(b*c+h*a),h*h-a*a-b*b+c*c]],dtype=np.int64)%p
    L=np.column_stack((A,A@mat%p*pow(z,-1,p)%p))
    assert not np.any((L*sgn)@L.T%p)
    return L
def kinematics(L,p=P):
    br=(L[0,:,None]*L[1,None,:]-L[1,:,None]*L[0,None,:])%p
    mass=(br**2%p*sgn[:,None]*sgn[None,:])%p
    sq=br*sgn[:,None]*sgn[None,:]%p;l=np.zeros((20,6),dtype=int)
    for k,(a,b,c) in enumerate(tri):l[k,[a,b,c]]=sq[[b,c,a],[c,a,b]]
    return np.array([mass[a,b] for a,b in edges]),l,(l*sgn)@l.T%p
def row(gr,kin,xi,p=P):
    T,mons,groups=gr;s,l,b=kin
    u=l@xi%p
    # Apply a functional on the two-dimensional quotient, so it must annihilate both lambda rows.
    # xi is supplied as a linear combination of the dual physical residual label vectors.
    vals=u[T]
    deriv=np.zeros(len(T),dtype=np.int64)
    for a,b0 in combinations(range(8),2):
        w=2*b[T[:,a],T[:,b0]]
        for j in range(8):
            if j!=a and j!=b0:w=w*vals[:,j]%p
        deriv+=w
    key,i,j,sign=mons.T
    r=np.add.reduceat(((deriv[key]%p)*s[i]%p*s[j]%p*sign)%p,groups)%p
    rhs=0
    for A in tri:
        if A[0]!=0:continue
        B=tuple(sorted(set(range(6))-set(A)));ia,ib=Ti[A],Ti[B]
        x=[int(s[Ei[z]]) for z in combinations(A,2)];y=[int(s[Ei[z]]) for z in combinations(B,2)]
        m=sum(x)%p;assert m==sum(y)%p
        q2=2*(prod(x)+prod(y))-m*sum(v*w for bounds in (x,y) for v,w in combinations(bounds,2))
        al,be=int(u[ia]),int(u[ib])
        rhs+=12*q2*(int(prod(sgn[list(A)]))*al**2*be**4+int(prod(sgn[list(B)]))*al**4*be**2)
    return np.append(r,-rhs%p)
def main():
    cols=orbits();gr=gridcols(cols);print('patterns/terms',len(gr[0]),len(gr[1]),flush=True)
    rng=np.random.default_rng(189);piv={};fixtures=[];stale=0
    for n in range(400):
        A=rng.integers(0,P,(2,3));v=rng.integers(0,P,4);L=frame(A,v)
        if L is None:continue
        kin=kinematics(L);args=rng.integers(0,P,20);xi=(args@kin[1])%P*sgn
        assert not np.any(L@xi%P)
        r=row(gr,kin,xi);rs=r.copy()
        for j,u in piv.items():
            if r[j]:r=(r-r[j]*u)%P
        nz=np.flatnonzero(r)
        if len(nz):
            j=int(nz[0]);piv[j]=r*pow(int(r[j]),-1,P)%P
            fixtures.append(dict(A=A.tolist(),quaternion=v.tolist(),xi=xi.tolist(),pivot=j))
            stale=0
        else:stale+=1
        if n%25==0:print(n,len(piv),'augmented',len(cols) in piv,flush=True)
        if len(cols) in piv or stale>25:break
    bad=len(cols) in piv;sol={}
    if not bad:
        for j,u in reversed(list(piv.items())):
            sol[j]=(int(u[-1])-sum(int(u[k])*z for k,z in sol.items()))%P
    out=dict(prime=P,columns=cols,rank_observed=len(piv),aug_pivot=bad,sparse_solution=[(k,z) for k,z in sol.items() if z],independent_fixtures=fixtures)
    (root/'three-dimensional-trace.json').write_text(json.dumps(out,separators=(',',':')))
    print('modular diagnostic',len(piv),bad,'solution support',len(out['sparse_solution']),flush=True)
if __name__=='__main__':main()
