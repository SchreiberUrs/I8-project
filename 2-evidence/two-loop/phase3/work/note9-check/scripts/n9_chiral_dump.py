"""SO2 test (X + Y = 0 with B_{e01+e23}) for the 'symmetric' chiral family (label (2,0,0) chiral factors,
node heights [5,5]) - the type of the 258 'symmetric' high-angular restorers - plus its T-label content."""
import os
import sys, json, itertools, random, numpy as np
sys.path.insert(0,os.environ.get('N9_BWORK','<private-archive>/n9/bwork')); sys.path.insert(0,os.environ.get('N9_ARCH','<private-archive>/n9/arch/research/work'))
import n9_fibre as F, n9_hook_rotation as HR, n9_high_angular_lib as HA, n9_so2_test as S, n9_project as Pj
import B5_sixplane_raw as A
from seven_gram_crossed_cartan import exterior_row
P=F.P
kind=sys.argv[3] if len(sys.argv)>3 else 'symmetric'
V,H,hw,basis=F.module(kind)
items=[(w,i,v) for w,vs in sorted(basis.items()) for i,v in enumerate(vs)]
zc=[(w,i,v) for w,i,v in items if sum(w)==0]
occ={'symmetric':(1,1),'alternating':(2,0)}[kind]
masks=[m for m in range(4096) if sum((m>>(2*h))&1 for h in range(6))==occ[0] and sum((m>>(2*h+1))&1 for h in range(6))==occ[1]]
start={'symmetric':3,'alternating':5}[kind]
j0=int(np.flatnonzero(V[:,start])[0]); f0=int(V[j0,start])
U=np.array([[int(a[j0,m])*pow(f0,-1,P)%P for m in masks] for (w,i,a) in zc],dtype=np.int64)
for r,(w,i,a) in enumerate(zc): assert np.array_equal(a[:,masks]%P,np.outer(V[:,start],U[r])%P)
GiU=np.zeros_like(U)
for w in sorted({w for w,_,_ in zc}):
    rows=[r for r,(ww,_,_) in enumerate(zc) if ww==w]
    GiU[rows]=HR.inv_mod(U[rows]@U[rows].T%P)@U[rows]%P
seed=int(sys.argv[1]); ncols=int(sys.argv[2])
rng=random.Random(4242)
Z,_=HR.JF.frames(seed); l=Z[[0,1,13,12]]; lab=[Z[2],Z[3],Z[4],Z[9],Z[10],Z[11]]
r4=exterior_row(l); r5={h:exterior_row(np.vstack((l,lab[h]))) for h in range(6)}
def values_nodes(terms,rowsnode):
    v=0
    for ix,s in terms:
        w=s
        for k,(n,ids) in enumerate(ix): w=w*rowsnode(k,n)[ids]%P
        v=v+w
    return np.broadcast_to(np.asarray(v%P,dtype=np.int64),(5040,)).copy()
def tvals(terms):
    out=np.zeros((len(masks),5040),dtype=np.int64)
    for k,m in enumerate(masks):
        if kind=='symmetric':
            a=[h for h in range(6) if (m>>(2*h))&1][0]; b=[h for h in range(6) if (m>>(2*h+1))&1][0]
            out[k]=values_nodes(terms,lambda i,n: r5[a] if i==0 else (r5[b] if i==1 else r4))
        else:
            hs=tuple(h for h in range(6) if (m>>(2*h))&1)
            r6=exterior_row(np.vstack([l]+[lab[h] for h in hs]))
            out[k]=values_nodes(terms,lambda i,n: r6 if i==0 else r4)
    return out
ms=np.array([HR.det(l[:,[2*i+s for i in v for s in (0,1)]])%P for v in HR.es],dtype=np.int64); mass=ms[HR.emap.T]
per=HR.perm_indices()
temps=[]
while len(temps)<6:
    g=A.graph([5,5] if kind=='symmetric' else [6],rng.choice([0,1,2]),rng)
    if g is None: continue
    t=A.prep(g)
    if not t or len(t)>28: continue
    tv=tvals(t)
    if np.any(tv): temps.append(tv)
results=[]; SAVE=[]
for c in range(ncols):
    a=temps[rng.randrange(len(temps))]; b=temps[rng.randrange(len(temps))]
    q=per(rng.sample(range(7),7)); ed=[rng.randrange(21) for _ in range(rng.choice([0,1,2]))]
    w=np.ones(5040,dtype=np.int64)
    for e in ed: w=w*mass[:,e]%P
    bq=b[:,q]; v=((a*w)%P@bq.T%P+(bq*w)%P@a.T%P)%P
    if not np.any(v): continue
    C=GiU@v%P@GiU.T%P
    def phi(ang,kmax):
        Phi={}
        for xx,(wa,ia,aa) in enumerate(zc):
            for yy,(wb,ib,bb) in enumerate(zc):
                cxy=int(C[xx,yy])
                if not cxy: continue
                PM=F._pair_matrix(aa,bb,H)
                for m in HA.targets_ang(aa,bb,ang,kmax):
                    val=F._read(m,PM)
                    if val: F.E.add(Phi,m,cxy*val)
        return Phi
    Phi2=phi(2,3); Phi4=phi(4,2); Phi6=phi(6,0); SAVE.append((Phi2,Phi4,Phi6))
    X=S.op(Phi2,(0,1),(2,3)); Y=S.op(Phi4,(2,3),(0,1))
    def occf(m): return tuple(sum((m>>(4*h+f))&1 for h in range(6)) for f in range(4))
    res={}
    for n in (6,10,14):
        k=(n-6)//4; tgt=(k+3,k+3,k,k)
        keys=sorted({m for m in list(X)+list(Y) if m.bit_count()==n and occf(m)==tgt})
        xv=np.array([X.get(m,0)%P for m in keys]); yv=np.array([Y.get(m,0)%P for m in keys])
        res[n]=dict(X=int(np.count_nonzero(xv)),Y=int(np.count_nonzero(yv)),zero_with_lam1=bool(np.all((xv+yv)%P==0)))
    # T-label content of the angular-two part
    labs=set()
    for wt in sorted({Pj.wt24(m) for m in Phi2}):
        for n in (4,8,12):
            pr=Pj.project(Phi2,wt,n)
            for cmp in pr['comps']: labs.add(str(cmp[0]))
    results.append(dict(col=c,res=res,T_labels=sorted(labs)))
    print(json.dumps(results[-1]),flush=True)

import pickle; pickle.dump(SAVE,open(f'phi_{kind}_{seed}_all.pkl','wb'))
