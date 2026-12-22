"""Degree 8, flavour weight (3,3,1,1) (an angular-two weight): is Phi in span(angular-two hw copies +
flavour descendants of angular-four hw at (4,4,0,0))?  Residual = non-'angular' GL4 types."""
import sys, json, itertools, numpy as np
import n9_high_angular_lib as HA, n9_project as Pj, n9_fibre as F
import B5_fourspan_extreme as E
P=Pj.P
seed=int(sys.argv[1]); col=int(sys.argv[2]); n=int(sys.argv[3]) if len(sys.argv)>3 else 8

import pickle
PK=sys.argv[4]; D=pickle.load(open(PK,'rb'))[col]
W=sys.argv[5]  # 'ang2' or 'ang4'
Phi=(D[0] if W=='ang2' else D[1]); Phi={m:z for m,z in Phi.items() if m.bit_count()==n}
def lowerflav(v,f):
    out={}
    for m,c in v.items():
        for i in range(6):
            r=E.move(m,4*i+f+1,4*i+f)
            if r: E.add(out,r[0],c*r[1])
    return out
w4=set(itertools.permutations((0,1,1,2)))
w6=set(itertools.permutations((0,0,1,1,1,1,2,2))) if n==12 else set()
w4b=set(itertools.permutations((0,1,1,2))) if n==12 else set()
tot=0; out={}
for wt in sorted({Pj.wt24(m) for m in Phi}):
    phi={m:z for m,z in Phi.items() if Pj.wt24(m)==wt}
    vecs=[]
    for nu in Pj.LABELS:
        if not Pj.L.valid(nu,wt): continue
        lw=[wd for wd,_ in Pj.L.module(nu,wt)]
        for ang,words in (((2,[()]),(4,w4),(6,w6)) if W=='ang2' else ((4,[()]),(6,w4b))):
            if not words: continue
            for cv in E.basis(n,nu,h=ang):
                for wd in lw:
                    x=dict(cv)
                    for i in wd: x=Pj.L.lower_f(x,i)
                    for fw in words:
                        y=dict(x)
                        for f in fw: y=lowerflav(y,f)
                        if y: vecs.append(y)
    keys=sorted(set().union(*[set(v) for v in vecs])|set(phi)) if vecs else sorted(phi)
    ix={m:i for i,m in enumerate(keys)}
    A=np.zeros((len(vecs),len(keys)),dtype=np.int64)
    for r,v in enumerate(vecs):
        for m,z in v.items(): A[r,ix[m]]=z%P
    piv=[]; r=0
    for c in range(A.shape[1]):
        i=next((i for i in range(r,A.shape[0]) if A[i,c]),None)
        if i is None: continue
        A[[r,i]]=A[[i,r]]; A[r]=A[r]*pow(int(A[r,c]),-1,P)%P
        nz=np.flatnonzero(A[:,c]); nz=nz[nz!=r]
        if len(nz): A[nz]=(A[nz]-np.outer(A[nz,c],A[r]))%P
        piv.append(c); r+=1
    g=np.zeros(len(keys),dtype=np.int64)
    for m,z in phi.items(): g[ix[m]]=z%P
    for i,c in enumerate(piv):
        if g[c]: g=(g-g[c]*A[i])%P
    nres=int(np.count_nonzero(g)); tot+=nres
    if nres: out[str(wt)]=[len(phi),nres]
print(json.dumps(dict(seed=seed,col=col,degree=n,phi_terms=len(Phi),outside_span_terms=tot,weights=out)),flush=True)
