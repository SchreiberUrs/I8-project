import os
import sys, json, time, pickle
import numpy as np
import n9_hook_rotation as HR, n9_fibre as F
def phis(ncols, seed, family='raw-six-211'):
    V,H,zc,masks31,GiU=HR.chiral_setup()
    tab=HR.theta_table(V,H,zc)
    rec=json.loads(open(os.path.join(os.environ.get('N9_BWORK','<private-archive>/n9/bwork'),'B5-raw-six-211.json')).read())
    gs=rec['templates']; ts=[[HR.A.prep(g) for g in gset] for gset in gs]
    flat=[t for tt in ts for t in tt]; off=np.cumsum([0]+[len(x) for x in ts])
    sel=[p[1] for p in rec['pivots']][:ncols]; pats=[rec['patterns'][i] for i in sel]
    Z,_=HR.JF.frames(seed); Avals,l=HR.template_values(flat,Z,masks31)
    ms=np.array([HR.det(l[:,[2*i+s for i in v for s in (0,1)]])%HR.P for v in HR.es],dtype=np.int64)
    mass=ms[HR.emap.T]; per=HR.perm_indices(); out=[]
    for c,(x,j,y,k,perm,ed) in enumerate(pats):
        a=Avals[off[x]+j]; b=Avals[off[y]+k]; q=per(perm)
        w=np.ones(5040,dtype=np.int64)
        for e in ed: w=w*mass[:,e]%HR.P
        bq=b[:,q]; v=((a*w)%HR.P@bq.T%HR.P+(bq*w)%HR.P@a.T%HR.P)%HR.P
        C=GiU@v%HR.P@GiU.T%HR.P; Phi={}
        for (xx,yy),cols in tab.items():
            cxy=int(C[xx,yy])
            if not cxy: continue
            for m,val in cols.items(): F.E.add(Phi,m,cxy*val)
        out.append(Phi)
    return out
if __name__=='__main__':
    n=int(sys.argv[1]); seed=int(sys.argv[2])
    t=time.time(); ph=phis(n,seed); pickle.dump(ph,open(f'phi_hook_{n}_{seed}.pkl','wb')); print('saved',len(ph),round(time.time()-t),flush=True)
