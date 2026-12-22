"""Angular-four / angular-six highest-weight content of the hook-correction fibre tensor Phi.
If zero, no higher-angular restoration is involved and the angular-two part is final."""
import os
import sys, json, itertools, numpy as np
import n9_hook_rotation as HR, n9_fibre as F, n9_project as Pj
import B5_fourspan_extreme as E
def targets_ang(a_, b_, ang):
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
            for k in range(0,5):
                n0=k+ang-both[0]; n1=k-both[1]
                if not (0<=n0<=len(free[0]) and 0<=n1<=len(free[1])): continue
                for c0 in itertools.combinations(free[0],n0):
                    for c1 in itertools.combinations(free[1],n1):
                        out.add(base|sum(c0)|sum(c1))
    return out
V,H,zc,masks31,GiU=HR.chiral_setup()
rec=json.loads(open(os.path.join(os.environ.get('N9_BWORK','<private-archive>/n9/bwork'),'B5-raw-six-211.json')).read())
gs=rec['templates']; ts=[[HR.A.prep(g) for g in gset] for gset in gs]
flat=[t for tt in ts for t in tt]; off=np.cumsum([0]+[len(x) for x in ts])
sel=[p[1] for p in rec['pivots']]
seed=int(sys.argv[1]) if len(sys.argv)>1 else 89801
Z,_=HR.JF.frames(seed); Avals,l=HR.template_values(flat,Z,masks31)
ms=np.array([HR.det(l[:,[2*i+s for i in v for s in (0,1)]])%HR.P for v in HR.es],dtype=np.int64)
mass=ms[HR.emap.T]; per=HR.perm_indices()
for ang in (4,6):
    tab={}
    for x,(wa,ia,a) in enumerate(zc):
        for y,(wb,ib,b) in enumerate(zc):
            PM=F._pair_matrix(a,b,H); cols={}
            for m in targets_ang(a,b,ang):
                v=F._read(m,PM)
                if v: cols[m]=v
            tab[x,y]=cols
    for c in range(2):
        x,j,y,k,perm,ed=rec['patterns'][sel[c]]
        a=Avals[off[x]+j]; b=Avals[off[y]+k]; q=per(perm)
        w=np.ones(5040,dtype=np.int64)
        for e in ed: w=w*mass[:,e]%HR.P
        bq=b[:,q]; v=((a*w)%HR.P@bq.T%HR.P+(bq*w)%HR.P@a.T%HR.P)%HR.P
        C=GiU@v%HR.P@GiU.T%HR.P; Phi={}
        for (xx,yy),cols in tab.items():
            cxy=int(C[xx,yy])
            if cxy:
                for m,val in cols.items(): F.E.add(Phi,m,cxy*val)
        # hw content: project on angular-'ang' hw copies (E.basis(n,nu,h=ang)) for every label, every weight/degree
        found={}
        for n in sorted({m.bit_count() for m in Phi}):
            kk=(n-2*ang)//4
            for wt in sorted({Pj.wt24(m) for m in Phi if m.bit_count()==n}):
                phi={m:z for m,z in Phi.items() if m.bit_count()==n and Pj.wt24(m)==wt}
                vecs=[]
                for nu in Pj.LABELS:
                    if not Pj.L.valid(nu,wt): continue
                    cps=E.basis(n,nu,h=ang)
                    words=[wd for wd,_ in Pj.L.module(nu,wt)]
                    for ci,cv in enumerate(cps):
                        for wd in words:
                            xx_=dict(cv)
                            for i in wd: xx_=Pj.L.lower_f(xx_,i)
                            vecs.append((nu,ci,xx_))
                if not vecs: continue
                keys=sorted(set().union(*[set(t[2]) for t in vecs])|set(phi)); ix={m:i for i,m in enumerate(keys)}
                Bm=np.zeros((len(vecs),len(keys)),dtype=np.int64)
                for r,t in enumerate(vecs):
                    for m,z in t[2].items(): Bm[r,ix[m]]=z%HR.P
                f=np.zeros(len(keys),dtype=np.int64)
                for m,z in phi.items(): f[ix[m]]=z%HR.P
                G=Bm@Bm.T%HR.P; rk,sol,_=Pj.solve_mod(G,Bm@f%HR.P)
                if rk<len(vecs): found[(n,wt)]='gram-singular'; continue
                al=sol[:,0]
                labs=sorted({str(vecs[r][0]) for r in range(len(vecs)) if al[r]})
                if labs: found[(n,str(wt))]=labs
        print('angular',ang,'column',c,'Phi terms',len(Phi),'hw components (degree,weight)->labels:',
              json.dumps({str(k):v for k,v in list(found.items())[:12]}), 'count',len(found),flush=True)
