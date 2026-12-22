"""Pointwise restorability: is the hook column's angular>=4 content at a split four-span point in the span of
the angular>=4 contents of the prior-label SO2-invariant families (symmetric, alternating, scalar chiral products)?
Top weights tested: flavour (4,4,0,0) [deg 8], (5,5,1,1) and (6,6,0,0) [deg 12]."""
import os
import sys, json, random, itertools, pickle, time, numpy as np
sys.path.insert(0,os.environ.get('N9_BWORK','<private-archive>/n9/bwork')); sys.path.insert(0,os.environ.get('N9_ARCH','<private-archive>/n9/arch/research/work'))
import n9_fibre as F, n9_hook_rotation as HR, n9_high_angular_lib as HA
import B5_sixplane_raw as A
from seven_gram_crossed_cartan import exterior_row
P=F.P
seed=int(sys.argv[1]); nsym=int(sys.argv[2]); nalt=int(sys.argv[3]); nsca=int(sys.argv[4]); NT=int(sys.argv[5]); ONLY8=len(sys.argv)>6 and sys.argv[6]=='only8'
Z,_=HR.JF.frames(seed); l=Z[[0,1,13,12]]; lab=[Z[2],Z[3],Z[4],Z[9],Z[10],Z[11]]
r4=exterior_row(l); r5={h:exterior_row(np.vstack((l,lab[h]))) for h in range(6)}
ms=np.array([HR.det(l[:,[2*i+s for i in v for s in (0,1)]])%P for v in HR.es],dtype=np.int64); mass=ms[HR.emap.T]
per=HR.perm_indices()
def occf(m): return tuple(sum((m>>(4*h+f))&1 for h in range(6)) for f in range(4))
TOP={(4,4,0,0),(5,5,1,1),(6,6,0,0)}
if len(sys.argv)>6 and sys.argv[6]=='only8': TOP={(4,4,0,0)}
if len(sys.argv)>6 and sys.argv[6].startswith('top='): TOP={tuple(map(int,t)) for t in sys.argv[6][4:].split(',')}
def setup(kind):
    V,H,hw,basis=F.module(kind)
    items=[(w,i,v) for w,vs in sorted(basis.items()) for i,v in enumerate(vs)]
    zc=[(w,i,v) for w,i,v in items if sum(w)==0]
    occ,start={'symmetric':((1,1),3),'alternating':((2,0),5),'hook':((3,1),23),'scalar':((0,0),0)}[kind]
    masks=[m for m in range(4096) if sum((m>>(2*h))&1 for h in range(6))==occ[0] and sum((m>>(2*h+1))&1 for h in range(6))==occ[1]]
    j0=int(np.flatnonzero(V[:,start])[0]); f0=int(V[j0,start])
    U=np.array([[int(a[j0,m])*pow(f0,-1,P)%P for m in masks] for (w,i,a) in zc],dtype=np.int64)
    GiU=np.zeros_like(U)
    for w in sorted({w for w,_,_ in zc}):
        rows=[r for r,(ww,_,_) in enumerate(zc) if ww==w]
        GiU[rows]=HR.inv_mod(U[rows]@U[rows].T%P)@U[rows]%P
    # theta tables restricted to top flavour weights (angular 4: k=0,1 ; angular 6: k=0)
    tab={}
    for x,(wa,ia,a) in enumerate(zc):
        for y,(wb,ib,b) in enumerate(zc):
            PM=F._pair_matrix(a,b,H); cols={}
            for ang,kmax in ((4,1),(6,0)):
                for m in HA.targets_ang(a,b,ang,kmax):
                    if occf(m) not in TOP: continue
                    v=F._read(m,PM)
                    if v: cols[m]=v
            tab[x,y]=cols
    return dict(zc=zc,masks=masks,GiU=GiU,tab=tab)
def values_nodes(terms,rowsnode):
    v=0
    for ix,s in terms:
        w=s
        for k,(n,ids) in enumerate(ix): w=w*rowsnode(k,n)[ids]%P
        v=v+w
    return np.broadcast_to(np.asarray(v%P,dtype=np.int64),(5040,)).copy()
def tvals(kind,terms,masks):
    out=np.zeros((len(masks),5040),dtype=np.int64)
    for k,m in enumerate(masks):
        if kind=='symmetric':
            a=[h for h in range(6) if (m>>(2*h))&1][0]; b=[h for h in range(6) if (m>>(2*h+1))&1][0]
            out[k]=values_nodes(terms,lambda i,n: r5[a] if i==0 else (r5[b] if i==1 else r4))
        elif kind=='scalar':
            out[k]=values_nodes(terms,lambda i,n: r4)
        else:
            hs=tuple(h for h in range(6) if (m>>(2*h))&1)
            r6=exterior_row(np.vstack([l]+[lab[h] for h in hs]))
            out[k]=values_nodes(terms,lambda i,n: r6 if i==0 else r4)
    return out
def column_vec(S,a,b,q,ed):
    w=np.ones(5040,dtype=np.int64)
    for e in ed: w=w*mass[:,e]%P
    bq=b[:,q]; v=((a*w)%P@bq.T%P+(bq*w)%P@a.T%P)%P
    C=S['GiU']@v%P@S['GiU'].T%P; Phi={}
    for (xx,yy),cols in S['tab'].items():
        c=int(C[xx,yy])
        if c:
            for m,val in cols.items(): F.E.add(Phi,m,c*val)
    return Phi
t0=time.time()
vecs=[]
rng=random.Random(777)
for kind,ncol,heights in (('symmetric',nsym,[5,5]),('alternating',nalt,[6]),('scalar',nsca,[])):
    S=setup(kind); print(kind,'setup',round(time.time()-t0),flush=True)
    temps=[]
    tries=0
    while len(temps)<NT and tries<20000:
        tries+=1
        g=A.graph(heights,rng.choice([0,1,2]) if heights else rng.choice([1,2,3]),rng)
        if g is None: continue
        tt=A.prep(g)
        if not tt or len(tt)>28: continue
        tv=tvals(kind,tt,S['masks'])
        if np.any(tv): temps.append(tv)
    for c in range(ncol):
        a=temps[rng.randrange(len(temps))]; b=temps[rng.randrange(len(temps))]
        q=per(rng.sample(range(7),7)); ed=[rng.randrange(21) for _ in range(rng.choice([0,1,2]))]
        vecs.append(column_vec(S,a,b,q,ed))
    print(kind,'columns',ncol,round(time.time()-t0),flush=True)
# hook column 0 angular>=4 content at the same top weights
hk={}
for ang,kmax in ((4,1),(6,0)):
    for m,z in HA.phi_for(seed,0,ang,kmax).items():
        if occf(m) in TOP: F.E.add(hk,m,z)
keys=sorted(set(hk).union(*[set(v) for v in vecs])); ix={m:i for i,m in enumerate(keys)}
M=np.zeros((len(vecs),len(keys)),dtype=np.int64)
for r,v in enumerate(vecs):
    for m,z in v.items(): M[r,ix[m]]=z%P
h=np.zeros(len(keys),dtype=np.int64)
for m,z in hk.items(): h[ix[m]]=z%P
r0=F.modrank(M); r1=F.modrank(np.vstack([M,h]))
# rank saturation check: rank of first half
rh=[F.modrank(M[:k]) for k in (len(vecs)//4,len(vecs)//2,3*len(vecs)//4)]
print(json.dumps(dict(seed=seed,H_columns=len(vecs),coords=len(keys),rank_H=r0,rank_H_first_half=rh,rank_H_plus_hook=r1,
     hook_in_span=(r1==r0),hook_terms=len(hk))),flush=True)
