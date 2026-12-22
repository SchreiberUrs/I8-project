"""Full Spin8 enhancement equations on the 96 Spin7 scalar contact columns."""
from math import comb,prod
from itertools import combinations
import json,sys
import numpy as np
import geometric_flag_basis as F
import spin7_trace_fibre as B
import three_dimensional_trace as H
from four_flag_trace_certificate import det
root=F.root
def rr(A,p):
    a=A.copy()%p;r=0;cols=[];ids=list(range(len(a)))
    for j in range(a.shape[1]):
        nz=np.flatnonzero(a[r:,j])
        if not len(nz):continue
        k=r+int(nz[0])
        if k!=r:a[[k,r]]=a[[r,k]];ids[k],ids[r]=ids[r],ids[k]
        a[r]=a[r]*pow(int(a[r,j]),-1,p)%p
        z=a[:,j].copy();z[r]=0;a=(a-z[:,None]*a[r])%p
        cols.append(j);r+=1
        if r==len(a):break
    return a[:r],cols,ids[:r]
def geometry(recs,p):
    ds=[]
    for rec in recs:
        a,b=rec['a'],rec['b']
        for h in range(rec['geometric_multiplicity']):
            for j,w in enumerate(B.basis(a,b,h)):
                ds.append({k:z*pow(comb(a-b,j),-1,p)%p for k,z in B.broken(w).items()})
    inds=sorted(set().union(*ds));arr=np.array([[d.get(i,0) for d in ds] for i in inds],dtype=np.int64)
    _,_,sel=rr(arr,p);assert len(sel)==23
    return arr[sel], [inds[i] for i in sel]
def frame_data(f,p):
    L=H.frame(np.array(f['A']),f['v'],p);s,l,b=H.kinematics(L,p)
    ls,rs=l[0],l[-1]
    m=int(b[0,0]);assert m
    x=(b[:,0]-b[:,-1])*pow(2*m,-1,p)%p;y=(b[:,0]+b[:,-1])%p
    assert (int(x[0]),int(y[0]))==(pow(2,-1,p),m)
    assert (int(x[-1]),int(y[-1]))==(pow(2,-1,p),-m%p)
    g=np.array([L[0,i]*L[1,j]-L[0,j]*L[1,i] for i,j in F.minors[2]])%p
    wt=np.array([H.sgn[i]*H.sgn[j] for i,j in F.minors[2]])
    U4=[]
    for z in F.minors[4]:
        n=tuple(sorted(set(range(6))-set(z)));U4.append(H.parity(z+n)*g[F.minors[2].index(n)])
    return s,x,y,g*wt%p,np.array(U4)%p
def vander(k,p):
    v=np.array([[pow(t,j,p) for j in range(k+1)] for t in range(k+1)],dtype=np.int64)
    a,cols,_=rr(np.column_stack((v,np.eye(k+1,dtype=np.int64))),p)
    assert cols==list(range(k+1));return a[:,k+1:]
def components(recs,f,p):
    s,x,y,U2,U4=frame_data(f,p);rows=[];ids=[];indices={}
    dims=sum(len(r['tableaux'])*r['geometric_multiplicity'] for r in recs)
    ncols=0
    for r in recs:
        a,b,n=r['a'],r['b'],r['n'];k=a-b;iv=vander(k,p)
        tt=np.arange(k+1)[:,None];u=(x[None,:]+tt*y[None,:])%p
        ws={2:U2[None,:],3:u,4:U4[None,:]}
        polys=[]
        for tab in r['tableaux']:
            t=tuple(map(tuple,tab))
            z=F.sym_table(t,n)[None,:].astype(np.int64)
            for w in t:z=z*ws[len(w)][:,F.maps[w]]%p
            samples=z.sum(axis=1)%p
            if len(samples)==1 and k:samples=np.repeat(samples,k+1)
            polys.append(iv@samples%p)
        pol=np.array(polys).T
        for h in range(r['geometric_multiplicity']):
            indices[a,b,h]=len(rows)
            z=np.zeros((k+1,dims+1),dtype=np.int64)
            z[:,ncols:ncols+len(polys)]=pol
            rows.extend(z);ncols+=len(polys)
    assert ncols==dims
    # The polynomial SU8 reference contributes the symmetric residual tensor l^4 r^4.
    # The common factor two fixes the normalization of the two star placements.
    samples=np.zeros(9,dtype=np.int64)
    tt=np.arange(9);u=(x[None,:]+tt[:,None]*y[None,:])%p
    for A in H.tri:
        if A[0]:continue
        C=tuple(sorted(set(range(6))-set(A)));v,w=H.Ti[A],H.Ti[C]
        X=[int(s[H.Ei[t]]) for t in combinations(A,2)];Y=[int(s[H.Ei[t]]) for t in combinations(C,2)]
        m=sum(X)%p;assert m==sum(Y)%p and m
        q=2*(prod(X)+prod(Y))-m*sum(c*d for arr in (X,Y) for c,d in combinations(arr,2))
        ppow=(u[:,v]*u[:,w])%p;ppow=ppow**2%p;ppow=ppow**2%p
        samples=(samples+(q*pow(m,-1,p)%p)*ppow)%p
    rhs=vander(8,p)@samples%p
    out=np.stack(rows);i=indices[8,0,0];out[i:i+9,-1]=-rhs%p
    return out
def main():
    recs=json.loads((root/'geometric-flag-basis.json').read_text());fs=json.loads((root/'four-flag-trace-certificate.json').read_text())['fixtures']
    p=1009;d,coords=geometry(recs,p)
    mats=[d@components(recs,f,p)%p for f in fs];A=np.vstack(mats)
    r,pivs,selected=rr(A,p)
    print('full geometric evaluation shape',A.shape,'rank',len(pivs),'RHS pivot',96 in pivs,flush=True)
    receipt=dict(prime=p,rank=len(pivs),pivots=pivs,selected=selected,broken_coords=coords)
    if 96 not in pivs:
        sol=np.zeros(96,dtype=np.int64);sol[pivs]=r[:,-1]
        assert not np.any((A[:,:96]@sol-A[:,-1])%p)
        receipt['solution']=sol.tolist()
    (root/'geometric-trace-map.json').write_text(json.dumps(receipt,indent=1))
if __name__=='__main__':main()
