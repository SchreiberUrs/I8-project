"""Constant and free physical neutral supercharges on regular rank-seven angular sites."""
from rank_three_angular_fields import geom,Q,wedge,hc,load
from clebsch_killing_algebra import BAS,rmgrad,kernels,compress,fluxT,spin,G,vec,sums
from clebsch_killing_volume import slash
from clebsch_killing_lift_rank import projected
from nine_ward_return import can,flat
from functools import cache
from itertools import product
from hashlib import sha256
from time import monotonic
import numpy as np,json,sys
def seeds(K,F):
    R=[];T=[]
    for k,c in zip(K[:8],F[:8]):
        f=wedge(k,c);vals=[fluxT(f,e) for e in BAS];T=compress(vals,T);R=compress([rmgrad(k,z)[0] for z in vals],R)
    return kernels(T),kernels(R)
def volume(K,F,e,p=1013):
    E=list(map(spin,e));n=len(e);kt=tuple(a+b for a,b in zip(K[8],K[9]));assert all(not G['bil'](a,slash(kt,b)) for a,b in product(E,repeat=2))
    M=(1<<n)-1
    signs=np.array([(-1)**sum((m>>i&1)*(not(m>>j&1)) for i in range(n) for j in range(i+1,n)) for m in range(M+1)],np.int64)
    def gen(k,c,leg):
        from clebsch_killing_volume import actions
        return projected(actions(k,(0,({},c)),E),leg)
    contrib=[]
    for i,j in ((0,1),(1,0)):
        A=gen(K[8],F[8][i],0);B=gen(K[9],F[9][j],1)[::-1]
        contrib.append(((signs[:,None]*A*B).sum(axis=0)%p))
    return np.array(contrib)
def run(full):
    st=monotonic();rec=[]
    for row,j,x,si in [(0,0,1,1),(83,2,1,1),(83,2,3,2),(112,3,2,3)]:
        K,F=geom(row,j,x,Q(si*si,2));const,free=seeds(K,F);E=list(map(spin,free));hard=[{(l,m):v for l,k in enumerate(K[8:]) for m,v in slash(k,e).items()} for e in E];red=kernels(compress(hard,[]),len(E))
        print('site',row,j,x,si,'constant/free',len(const),len(free),'nontrivial generators',[(list(k),list(k.values())) for k in free if len(k)!=1 or next(iter(k)) not in (0,1,2,4,8,16)],'hard redundancies',red,'seconds',round(monotonic()-st,1),flush=True)
        r=dict(row=row,axis=j,split=x,s=str(Q(si*si,2)),constant_dim=len(const),free_dim=len(free),hard_redundancy=len(red),free=[{str(k):str(c) for k,c in d.items()} for d in free])
        if full and row==83 and si==1:
            assert not red
            v=volume(K,F,free);r['individual_control_residues']=[int(u[0]) for u in v];r['sum_control_residues']=((v[0]+v[1])%1013).tolist()
            print('hard volume at 100 product duals; nonzero',np.count_nonzero((v[0]+v[1])%1013),'first',r['sum_control_residues'][:4],flush=True)
        rec.append(r)
    if '--save' in sys.argv:(hc.HERE/'rank-three-angular-killing.json').write_text(json.dumps(dict(sample=rec),indent=2)+'\n',encoding='ascii')
if __name__=='__main__':run('--volume' in sys.argv)

