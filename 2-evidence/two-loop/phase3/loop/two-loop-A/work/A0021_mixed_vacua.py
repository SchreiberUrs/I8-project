"""Charge-balanced mixed metric/three-form Clifford quartets at a reusable four-plane site."""
from functools import cache
from itertools import combinations,product
from pathlib import Path
from time import perf_counter
import json,sys
import physical_gravitino_cut
import numpy as np
from flint import fmpq_mat,fmpz_mat
from A0013_angular_transfer import controls
from A0021_fixture import mom,dot
B=Path(__file__).resolve().parents[2]/'two-loop-B'/'work'
sys.path.append(str(B))
from B19_pauli_data import gammas,sign
from B19_curves import centre,DUAL
from B19_form_vacua import compute
def run():
    st=perf_counter();p=centre(9)[:4];g=gammas();I=np.eye(11,dtype=np.int64);Z=np.zeros((32,32),dtype=np.int64)
    @cache
    def blade(mask):
        if not mask:return np.eye(32,dtype=np.int64)
        v=mask&-mask;i=v.bit_length()-1;j=DUAL[i];a=mask^v;out=g[i]@blade(a)
        if a>>j&1:out=out-(-1)**((a% (1<<j)).bit_count())*blade(a^(1<<j))
        return out
    def slash(x):
        return sum((int(q)*g[i] for i,q in enumerate(x) if q),Z.copy())
    def form(vs):
        data={0:1}
        for v in vs:
            z={}
            for m,a in data.items():
                for i,q in enumerate(v):
                    if q and not m>>i&1:
                        k=m|(1<<i);z[k]=z.get(k,0)+int(q)*a*sign(m,1<<i)
            data={k:q for k,q in z.items() if q}
        return data
    def matrix(p,kind,vs):
        if kind=='H':
            j=vs[0];a=slash(j)@slash(p);D=[int(j[i])*a for i in range(11)]
        else:
            f=form([p,*vs]);F=sum((a*blade(m) for m,a in f.items()),Z.copy())
            D=[]
            for i in range(11):
                it=sum((a*(-1)**((m%(1<<i)).bit_count())*blade(m^(1<<i)) for m,a in f.items() if m>>i&1),Z.copy())
                D.append(g[DUAL[i]]@F-3*it)
        i=next(k for k,q in enumerate(p) if q)
        A=np.concatenate([int(p[i])*D[k]-int(p[k])*D[i] for k in range(11) if k!=i])
        M=fmpq_mat(A.T.tolist()).rref()[0]
        ix=[next(j for j in range(M.ncols()) if M[k,j]) for k in range(M.nrows()) if any(M[k,j] for j in range(M.ncols()))]
        assert len(ix)==8;return A[ix]
    banks=[]
    for i,x in enumerate(p):
        x=np.array(x,dtype=np.int64);ev=[]
        for j,k in ((0,1),(5,6)):
            t=x[DUAL[k]]*I[j]-x[DUAL[j]]*I[k]
            if np.any(t) and fmpq_mat([x.tolist(),t.tolist()]).rank()==2:ev.append(t)
        allstates={'H+':('H',[I[4]]),'H-':('H',[I[9]]),'C+':('C',[I[2],I[3],I[4]]),'C-':('C',[I[7],I[8],I[9]])}
        for l,v in enumerate((I[2],I[3],I[7],I[8])):allstates['H0'+str(l)]=('H',[v])
        for l,t in enumerate(ev):
            for j,(a,b) in enumerate(((2,3),(7,8),(2,8),(3,7))):allstates['C0'+str(4*l+j)]=('C',[I[a],I[b],t])
        local={}
        for k,(sp,vs) in allstates.items():
            assert all(not dot(x,a) and all(not dot(a,b) for b in vs) for a in vs)
            local[k]=matrix(x,sp,vs)
        banks.append(local)
    def det(labels):return int(fmpz_mat(np.concatenate([b[k] for b,k in zip(banks,labels)]).tolist()).det())
    old=compute();assert det(('C+','C+','C-','C-'))==int(old['thirty_two_minor'])
    recipes=[('four_metric',['H+','H+','H-','H-']),('two_metric_two_form',['H+','H-','C+','C-']),
        ('one_metric_three_form',['H+','C-','C-','C0']),('three_metric_one_form',['H+','H-','H0','C0'])]
    from itertools import permutations
    reports={}
    for name,template in recipes:
        win=None;count=0
        for pattern in sorted(set(permutations(template))):
            for ks in product(*[[k for k in b if k.startswith(t)] for b,t in zip(banks,pattern)]):
                count+=1;v=det(ks)
                if v:win=[ks,str(v)];break
            if win:break
        reports[name]=dict(witness=win,checked=count)
    print(json.dumps(dict(momenta=[list(x) for x in p],hard_normal_weights={'H+':4,'H-':-4,'C+':2,'C-':-2,'H0':0,'C0':0},
        each_creation_rank=8,recipes=reports,three_form_control=str(det(('C+','C+','C-','C-'))),seconds=perf_counter()-st),indent=2))
if __name__=='__main__':controls();run()

