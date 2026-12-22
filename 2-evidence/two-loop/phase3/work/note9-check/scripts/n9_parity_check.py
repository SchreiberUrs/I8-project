import os
import sys, pickle, json, numpy as np
import n9_hook_rotation as HR, n9_fibre as F, n9_project as Pj
# recompute Phi for column 0 with all degrees 4..20 (kmax=4) and test Phi_{24-n} = reflect(Phi_n)
V,H,zc,masks31,GiU=HR.chiral_setup()
tab={}
for x,(wa,ia,a) in enumerate(zc):
    for y,(wb,ib,b) in enumerate(zc):
        PM=F._pair_matrix(a,b,H); cols={}
        for m in F.targets(a,b,kmax=4):
            v=F._read(m,PM)
            if v: cols[m]=v
        tab[x,y]=cols
rec=json.loads(open(os.path.join(os.environ.get('N9_BWORK','<private-archive>/n9/bwork'),'B5-raw-six-211.json')).read())
gs=rec['templates']; ts=[[HR.A.prep(g) for g in gset] for gset in gs]
flat=[t for tt in ts for t in tt]; off=np.cumsum([0]+[len(x) for x in ts])
sel=[p[1] for p in rec['pivots']]
seed=int(sys.argv[1]) if len(sys.argv)>1 else 89801
Z,_=HR.JF.frames(seed); Avals,l=HR.template_values(flat,Z,masks31)
ms=np.array([HR.det(l[:,[2*i+s for i in v for s in (0,1)]])%HR.P for v in HR.es],dtype=np.int64)
mass=ms[HR.emap.T]; per=HR.perm_indices()
out=[]
for c in range(3):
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
    ref=Pj.E.reflect(Phi)
    res={}
    for n in (4,8,12,16,20):
        a_={m:z for m,z in Phi.items() if m.bit_count()==n}
        r_={m:z for m,z in ref.items() if m.bit_count()==n}
        same=all((a_.get(m,0)-r_.get(m,0))%HR.P==0 for m in set(a_)|set(r_))
        anti=all((a_.get(m,0)+r_.get(m,0))%HR.P==0 for m in set(a_)|set(r_))
        res[n]=dict(terms=len(a_),reflect_equal=same,reflect_minus=anti)
    print(c,res,flush=True); out.append(res)
pickle.dump(out,open(f'parity_check_{seed}.pkl','wb'))
