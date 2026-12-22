"""Five-plane first transverse derivative on an actual 4+5 GX wall.
A single Lorentz transformation flattens the five-wave daughter. The four-wave
daughter and all tester little maps remain differentiated. Cofactors avoid any
division by a particular exterior tester's vanishing projection."""
from A0011_transverse_rows import frame as raw,controls,digest,W,bw
from A0011_coupled_low import low
from A0010_angular import O,J
from B6_gx_absolute import frame,T,component,drop
from fractions import Fraction as Q
from itertools import combinations,product
from flint import fmpq_mat
from functools import cache
from pathlib import Path
from math import prod
import numpy as np,json
def mat(a):
    return fmpq_mat([[str(a0) for a0 in r] for r in a])
def arr(m):
    return np.array([[Q(str(x)) for x in row] for row in m.tolist()],object)
def det(a):return Q(str(mat(a).det()))
def ddet(a,b):
    if not np.any(b):return Q(0)
    return sum(det(np.column_stack([b[:,j] if j==k else a[:,j] for j in range(a.shape[1])])) for k in range(a.shape[1]) if any(b[:,k]))
def comp(a):return np.array([0,Q(1)/a[0]] if a[0] else [-Q(1)/a[1],0],object)
def columns(A,n):
    l,t,li,ti,tail=frame(A);l=list(map(lambda u:np.array(u,object),l));t=list(map(lambda u:np.array(u,object),t))
    B=T.four(l,t);B=np.array(B,object)
    bs=np.hsplit(B,7);D=[np.array([[0,q*b0[0]],[0,q*b0[1]],[q*a[0],0],[q*a[1],0]],object) for a,b0,q in zip(map(comp,t),map(comp,l),n)]
    assert sum(n)==0 and not np.any(sum(d@J@b.T+b@J@d.T for d,b in zip(D,bs)))
    gens=[]
    for a,b in np.ndindex(2,2):
        x=np.zeros((2,2),object);x[a,b]=1;zero=0*x
        G=np.block([[zero,x],[J@x.T@J,zero]])
        assert not np.any(G.T@O+O@G);gens.append(G)
    pm=[b@J@b.T for b in bs]
    system=mat([[(g@pm[k]+pm[k]@g.T)[0,1] for g in gens] for k in tail])
    rhs=mat([[-(D[k]@J@bs[k].T+bs[k]@J@D[k].T)[0,1]] for k in tail])
    c=arr(system.solve(rhs)).ravel();G=sum((g*v for g,v in zip(gens,c)),gens[0]*0)
    D=[d+G@b for d,b in zip(D,bs)];K={}
    for k in tail:
        b,d=bs[k],D[k];assert not np.any(d@J@b.T+b@J@d.T)
        ids=next(list(s) for s in combinations(range(4),2) if det(b[list(s)]))
        K[k]=arr(mat(b[ids]).solve(mat(d[ids])));assert np.array_equal(b@K[k],d)
    order=list(A)+tail;B=np.column_stack([bs[i] for i in order]);DB=np.column_stack([D[i] for i in order])
    L=B[:,:6];DL=DB[:,:6];I=np.eye(6,dtype=int).astype(object)
    @cache
    def co(i,j):
        if i==j:return (0,0)
        m=np.vstack((L,I[[i,j]]));dm=np.vstack((DL,I[[i,j]]*0));return det(m),ddet(m,dm)
    a,b=next((i,j) for i,j in combinations(range(6),2) if co(i,j)[0]);h,dh=co(a,b)
    C=np.zeros((14,8),object);DC=C.copy();C[:,:4]=T.little(7)@B.T;DC[:,:4]=T.little(7)@DB.T
    for i in range(6):
        C[i,4],DC[i,4]=co(i,b);v,dv=co(a,i);C[i,5]=v/h;DC[i,5]=(dv-C[i,5]*dh)/h
    ll=[li]+[l[k] for k in tail];tt=[ti]+[t[k] for k in tail]
    LR=T.four(ll,tt);parent=LR[:,:2];ids=next(list(s) for s in combinations(range(4),2) if det(parent[list(s)]))
    left=arr(mat(parent[ids]).inv());W0=np.zeros((14,10),object);DW=W0.copy()
    W0[:6,:2]=(-J@left@(L@T.little(3))[ids]).T
    DW[:6,:2]=(-J@left@(DL@T.little(3))[ids]).T
    W0[6:,2:]=np.eye(8,dtype=int)
    for a,k in enumerate(tail):
        DW[6+2*a:8+2*a,2+2*a:4+2*a]=-K[k]
    rv=T.c4.residual_vector(ll,tt);v=next(w for w in T.c4.dual(ll,tt) if T.c4.dot(rv,w));v=T.m.scale(v,1/T.c4.dot(rv,v))
    R=np.zeros((2,10),object);R[0,::2]=rv;R[1,1::2]=v
    X=T.little(5)@R.T@(-J);C[:,6:]=W0@X;DC[:,6:]=DW@X
    inv=np.argsort([2*k+a for k in order for a in (0,1)])
    return C[inv],DC[inv],ll,tt,R,prod(T.m.s([l[k] for k in A]+[li],[t[k] for k in A]+[tuple(-q for q in ti)],i,j) for i,j in combinations(range(3),2))
def source(A,n,expose=False):
    C,D,ll,tt,R,pi=columns(A,n)
    @cache
    def parts(w):
        ids=low.word_ids(w);k=len(ids)-6
        if k not in (0,1,2):return ()
        m=C[list(ids)];d=D[list(ids)];v=[]
        for s in combinations((6,7),k):
            ix=[*range(6),*s];v.append((det(m[:,ix]),ddet(m[:,ix],d[:,ix])))
        return v
    @cache
    def coeff(k,idx):
        I=[[Q(int(i==j)) for j in range(2)] for i in range(2)]
        rr=[[] if k==0 else [I[i]] if k==1 else I for i in idx]
        cl,r4,d5=T.fivebody(ll,tt,rr)
        return -d5-pi*r4
    @cache
    def calc(ws):
        ps=[parts(w) for w in ws];n=len(ps[0]);assert all(len(r)==n for r in ps)
        if not n:return (0,0)
        k=len(low.word_ids(ws[0]))-6;s=v=Q(0)
        for ix in product(range(n),repeat=4):
            b=coeff(k,ix);p=[r[i] for r,i in zip(ps,ix)];s+=b*prod(q for q,t in p)
            v+=b*sum(t*prod(q for j,(q,d) in enumerate(p) if j!=i) for i,(q,t) in enumerate(p) if t)
        return s,v
    return (calc,parts,coeff) if expose else calc
def main():
    controls();A=(0,3,6);n=[Q(2,3)]*3+[-2,0,0,0]
    calc,parts,coeff=source(A,n,True);controls0=[]
    # With a common hole in all eight endpoint flavours, compare with a
    # literal cubic+five-wave projection in completely different coordinates.
    for k in range(4):
        w=sum((1,0,3,2)[3*int(j!=k)]<<(2*j) for j in range(4))
        h,s=component(A,[w]*4);v,d=calc((w,)*4);assert v==h,(k,v,h)
        controls0.append([k,str(v),str(d)])
    from math import lcm
    def contraction(words):
        words0={v for ws in words for v in ws};N=D=Q(0)
        for k in range(3):
            ss={v:parts(v) for v in words0 if len(low.word_ids(v))==k+6}
            if not ss:continue
            den=lcm(*(Q(x).denominator for z in ss.values() for pair in z for x in pair))
            ints={w:[(int(a*den),int(b*den)) for a,b in z] for w,z in ss.items()}
            t=len(next(iter(ss.values())));coef=[(ix,coeff(k,ix)) for ix in product(range(t),repeat=4)]
            dc=lcm(*(Q(b).denominator for ix,b in coef));coef=[(ix,int(b*dc)) for ix,b in coef if b]
            @cache
            def two(a,b,i,j):
                u,v=ints[a][i];w,z=ints[b][j];return u*w,u*z+v*w
            H=K=0
            for (a,b,c,d),v in words.items():
                if a not in ints:continue
                assert b in ints and c in ints and d in ints
                for (i,j,m,n),h in coef:
                    x,y=two(a,b,i,j);z,f=two(c,d,m,n)
                    H+=v*h*x*z;K+=v*h*(x*f+y*z)
            N+=Q(H,dc*den**4);D+=Q(K,dc*den**4)
        return N,D
    row=raw(6);res=[]
    for ch in (2,3,4):
        from collections import Counter
        grouped=Counter()
        for w,v in row[ch].items():grouped[tuple(low.unpack(w))]+=v
        N,D=contraction(grouped)
        assert not N,(ch,N)
        res.append(str(7*D/840))
    return dict(side=A,fixture='B6 physical finite wall, raised-low scale 2, normal z6=-tau',ordinary_spinor_channels=[4,5,6],transverse_trace=res,independent_extreme=controls0,
      inputs={p.name:digest(p) for p in (Path(__file__),W/'A0011_transverse_rows.py',bw/'B6_gx_absolute.py',bw/'B7-small-velocity.json',Path(T.__file__))})
if __name__=='__main__':print(json.dumps(main(),indent=1))
