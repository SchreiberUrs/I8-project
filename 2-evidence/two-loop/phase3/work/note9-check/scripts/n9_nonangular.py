"""Is the hook fibre tensor at flavour weight (4,4,0,0) (degree 8) entirely angular-four highest weight?
Residual = components in non-'angular' GL4 types (e.g. (5,3,0,0),(6,2,0,0)), which higher-angular restoration does not remove."""
import sys, json, numpy as np
import n9_high_angular_lib as HA, n9_project as Pj
import B5_fourspan_extreme as E
P=Pj.P
seed=int(sys.argv[1]); col=int(sys.argv[2])
Phi4=HA.phi_for(seed,col,4,kmax=0)   # occupancy (4,4,0,0), degree 8
def occ(m): return tuple(sum((m>>(4*h+f))&1 for h in range(6)) for f in range(4))
assert all(occ(m)==(4,4,0,0) for m in Phi4)
tot_res=0; tot=0; out={}
for wt in sorted({Pj.wt24(m) for m in Phi4}):
    phi={m:z for m,z in Phi4.items() if Pj.wt24(m)==wt}
    vecs=[]
    for nu in Pj.LABELS:
        if not Pj.L.valid(nu,wt): continue
        words=[wd for wd,_ in Pj.L.module(nu,wt)]
        for cv in E.basis(8,nu,h=4):
            for wd in words:
                x=dict(cv)
                for i in wd: x=Pj.L.lower_f(x,i)
                vecs.append(x)
    keys=sorted(set().union(*[set(v) for v in vecs])|set(phi)) if vecs else sorted(phi)
    ix={m:i for i,m in enumerate(keys)}
    f=np.zeros(len(keys),dtype=np.int64)
    for m,z in phi.items(): f[ix[m]]=z%P
    if vecs:
        B=np.zeros((len(vecs),len(keys)),dtype=np.int64)
        for r,v in enumerate(vecs):
            for m,z in v.items(): B[r,ix[m]]=z%P
        G=B@B.T%P; rk,sol,_=Pj.solve_mod(G,B@f%P)
        assert rk==len(vecs)
        res=(f-sol[:,0]@B)%P
    else: res=f
    nres=int(np.count_nonzero(res)); tot_res+=nres; tot+=len(phi)
    if nres: out[str(wt)]=[len(phi),nres]
print(json.dumps(dict(seed=seed,col=col,phi_terms=tot,residual_terms=tot_res,weights_with_residual=out)),flush=True)
