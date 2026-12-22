"""Angular-four / angular-six highest-weight content of the hook-correction fibre tensor Phi.
If zero, no higher-angular restoration is involved and the angular-two part is final."""
import os
import sys, json, itertools, numpy as np
import n9_hook_rotation as HR, n9_fibre as F, n9_project as Pj
import B5_fourspan_extreme as E
def targets_ang(a_, b_, ang, kmax=4):
    sa=[int(m) for m in np.flatnonzero(np.any(a_,axis=0))]; sb=[int(m) for m in np.flatnonzero(np.any(b_,axis=0))]
    out=set()
    for L in sa:
        for R in sb:
            base=0; free=[[],[]]; both=[0,0]; none=[0,0]
            for r in range(12):
                h,s=divmod(r,2); A=4*h+2*s; B=4*((h+3)%6)+2*s+1
                l,y=(L>>r)&1,(R>>r)&1
                if (l,y)==(0,0): base|=1<<B; none[s]+=1
                elif (l,y)==(1,1): base|=1<<A; both[s]+=1
                else: free[s].append((1<<A)|(1<<B))
            if both[0]!=none[0] or both[1]!=none[1]: continue
            for k in range(0,kmax+1):
                n0=k+ang-both[0]; n1=k-both[1]
                if not (0<=n0<=len(free[0]) and 0<=n1<=len(free[1])): continue
                for c0 in itertools.combinations(free[0],n0):
                    for c1 in itertools.combinations(free[1],n1):
                        out.add(base|sum(c0)|sum(c1))
    return out

_S={}
def setup(seed):
    if seed in _S: return _S[seed]
    V,H,zc,masks31,GiU=HR.chiral_setup()
    rec=json.loads(open(os.path.join(os.environ.get('N9_BWORK','<private-archive>/n9/bwork'),'B5-raw-six-211.json')).read())
    gs=rec['templates']; ts=[[HR.A.prep(g) for g in gset] for gset in gs]
    flat=[t for tt in ts for t in tt]; off=np.cumsum([0]+[len(x) for x in ts])
    sel=[p[1] for p in rec['pivots']]
    Z,_=HR.JF.frames(seed); Avals,l=HR.template_values(flat,Z,masks31)
    ms=np.array([HR.det(l[:,[2*i+s for i in v for s in (0,1)]])%HR.P for v in HR.es],dtype=np.int64)
    mass=ms[HR.emap.T]; per=HR.perm_indices()
    _S[seed]=(V,H,zc,GiU,rec,off,sel,Avals,mass,per)
    return _S[seed]
def phi_for(seed,col,ang,kmax):
    V,H,zc,GiU,rec,off,sel,Avals,mass,per=setup(seed)
    x,j,y,k,perm,ed=rec['patterns'][sel[col]]
    a=Avals[off[x]+j]; b=Avals[off[y]+k]; q=per(perm)
    w=np.ones(5040,dtype=np.int64)
    for e in ed: w=w*mass[:,e]%HR.P
    bq=b[:,q]; v=((a*w)%HR.P@bq.T%HR.P+(bq*w)%HR.P@a.T%HR.P)%HR.P
    C=GiU@v%HR.P@GiU.T%HR.P; Phi={}
    for xx,(wa,ia,aa) in enumerate(zc):
        for yy,(wb,ib,bb) in enumerate(zc):
            cxy=int(C[xx,yy])
            if not cxy: continue
            PM=F._pair_matrix(aa,bb,H)
            for m in targets_ang(aa,bb,ang,kmax):
                val=F._read(m,PM)
                if val: F.E.add(Phi,m,cxy*val)
    return Phi
