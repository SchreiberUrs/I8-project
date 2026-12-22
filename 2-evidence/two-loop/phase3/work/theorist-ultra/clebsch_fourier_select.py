"""Select an affordable separating family by the total count of ordered neutral polarization words."""
from math import factorial,prod
from collections import Counter
import json,sys
from clebsch_fourier_margin import tables,np,gz,pf
from clebsch_upper_projection import hc,Projection
def multinom(ns):return factorial(sum(ns))//prod(factorial(int(v)) for v in ns)
def select(regular=False):
    p=1009;z=np.load(hc.HERE/'clebsch-separating-fourier-margins.npz')
    margins=z['margins'];a=z['local'].reshape(-1,787);n=len(z['local'][0])
    proj=Projection(p);b,u=proj.project(a)
    star=np.array([pf(x,p) for x in gz('local-data')['particular']],np.int64)
    mat=np.column_stack((b,u,a@star%p))
    jobs=[]
    if regular:
        from charged_recoil_geometry import bad,frames
        fs=frames(n,3,3)
    for g,(m,h) in enumerate(margins):
        order_cost=multinom(m)*multinom(h);const=len(tables(tuple(m),tuple(h)))
        jobs.extend((order_cost,const,g*n+j) for j in range(n))
    piv={};support=[]
    for cost,nt,ind in sorted(jobs):
        if regular:
            g,j=divmod(ind,n);m,ng=map(tuple,margins[g])
            if bad(fs[j],m,ng)[0]:continue
        v=mat[ind].copy();rel=np.zeros(432,np.int64);rel[len(support)]=1
        while np.any(v):
            i=int(np.flatnonzero(v)[0]);k=int(v[i])
            if i not in piv:break
            w,co=piv[i];v=(v-k*w)%p;rel=(rel-k*co)%p
        if not np.any(v):continue
        support.append(ind)
        if i==430:
            keep=[j for j in range(len(support)) if rel[j]]
            idx=[support[j] for j in keep];weights=[int(rel[j]*pow(k,-1,p)%p) for j in keep]
            proof=np.array(weights)@mat[idx]%p;assert int(proof[-1])==1 and not np.any(proof[:-1])
            d=dict(prime=p,labels=[(int(j//n),int(j%n)) for j in idx],margins=margins.tolist(),
                   modular_weights=weights,ordered_neutral_cost=sum(jobs[j][0] for j in idx),constituents=sum(jobs[j][1] for j in idx))
            print('modular support',len(idx),'group counts',Counter(j//n for j in idx),'constituents',d['constituents'],
                  'ordered neutral cost',d['ordered_neutral_cost'],'relative to 231 generic',round(d['ordered_neutral_cost']/(231*factorial(8)),4),flush=True)
            return d
        sc=pow(k,-1,p);piv[i]=(v*sc%p,rel*sc%p)
    raise ValueError("no separating selection")
if __name__=="__main__":
    regular='--regular' in sys.argv;d=select(regular)
    if '--save' in sys.argv:(hc.HERE/('clebsch-regular-selected.json' if regular else 'clebsch-fourier-selected.json')).write_text(json.dumps(d,indent=2)+'\n',encoding='ascii')

