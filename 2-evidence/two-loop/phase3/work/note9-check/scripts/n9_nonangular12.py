"""Degree 12, flavour weight (5,5,1,1): decompose the hook fibre tensor into
angular-four highest-weight part + angular-six flavour descendants + residual (non-'angular' GL4 types)."""
import sys, json, itertools, numpy as np
import n9_high_angular_lib as HA, n9_project as Pj
import B5_fourspan_extreme as E
P=Pj.P
seed=int(sys.argv[1]); col=int(sys.argv[2])
Phi=HA.phi_for(seed,col,4,kmax=1)
Phi={m:z for m,z in Phi.items() if m.bit_count()==12}
def lowerflav(v,f):
    out={}
    for m,c in v.items():
        for i in range(6):
            r=E.move(m,4*i+f+1,4*i+f)
            if r: E.add(out,r[0],c*r[1])
    return out
words=set(itertools.permutations((0,1,1,2)))
res_total=0; out={}
for wt in sorted({Pj.wt24(m) for m in Phi}):
    phi={m:z for m,z in Phi.items() if Pj.wt24(m)==wt}
    vecs=[]
    for nu in Pj.LABELS:
        if not Pj.L.valid(nu,wt): continue
        lw=[wd for wd,_ in Pj.L.module(nu,wt)]
        for cv in E.basis(12,nu,h=4):
            for wd in lw:
                x=dict(cv)
                for i in wd: x=Pj.L.lower_f(x,i)
                vecs.append(('a4',x))
        for cv in E.basis(12,nu,h=6):
            for wd in lw:
                x=dict(cv)
                for i in wd: x=Pj.L.lower_f(x,i)
                for fw in words:
                    y=dict(x)
                    for f in fw: y=lowerflav(y,f)
                    if y: vecs.append(('a6',y))
    keys=sorted(set().union(*[set(v) for _,v in vecs])|set(phi)) if vecs else sorted(phi)
    ix={m:i for i,m in enumerate(keys)}
    f=np.zeros(len(keys),dtype=np.int64)
    for m,z in phi.items(): f[ix[m]]=z%P
    if vecs:
        B=np.zeros((len(vecs),len(keys)),dtype=np.int64)
        for r,(_,v) in enumerate(vecs):
            for m,z in v.items(): B[r,ix[m]]=z%P
        # reduce to independent rows, then least-squares via Gram
        import n9_fibre as F
        rk=F.modrank(B)
        # row-reduce B to a basis
        A=B.copy()%P; piv=[]; r=0
        for c in range(A.shape[1]):
            i=next((i for i in range(r,A.shape[0]) if A[i,c]),None)
            if i is None: continue
            A[[r,i]]=A[[i,r]]; A[r]=A[r]*pow(int(A[r,c]),-1,P)%P
            nz=np.flatnonzero(A[:,c]); nz=nz[nz!=r]
            if len(nz): A[nz]=(A[nz]-np.outer(A[nz,c],A[r]))%P
            piv.append(c); r+=1
        A=A[:r]
        # membership test: is f in row space of A?
        g=f.copy()
        for i,c in enumerate(piv):
            if g[c]: g=(g-g[c]*A[i])%P
        nres=int(np.count_nonzero(g))
    else: nres=len(phi)
    res_total+=nres
    if nres: out[str(wt)]=[len(phi),nres]
print(json.dumps(dict(seed=seed,col=col,phi_terms=len(Phi),outside_span_terms=res_total,weights=out)),flush=True)
