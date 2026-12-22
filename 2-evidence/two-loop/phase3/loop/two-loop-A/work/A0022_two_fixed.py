"""Retain two physical hard Clifford vacua while prescribing the numbers of external gravitini on the other five legs."""
from itertools import combinations,product
from math import comb
from time import perf_counter
import json
import numpy as np
from A0022_fixed_parity import matrix,columns,frame
from A0022_fermion_vacua import formula,E
from A0013_angular_transfer import controls
from flint import fmpz_mat
def algebra():
    out=[]
    for m in (2,3,4,5):
        s=(1,)*m
        for d in range(1,m):
            rows=columns(m,s,d)
            for i,j in [(a,b) for a in range(m) for b in range(m) if a!=b]:
                B=[sum(1<<k for k in z) for z in combinations(range(m),d) if i in z and j not in z]
                X=fmpz_mat([[v.get(h,0) for v in rows] for h in B])
                v=X.det();assert v and X.nrows()==comb(m-2,d-1)
                out.append([m,d,i,j,str(v)])
    return out
def hard():
    p=E[0];t=(1,1,1);z=(-1,-1,-1);data=[]
    for kind in ('H','C','S','x'):
        ps=[formula(p,kind,sign,0) for sign in (t,z)]
        M=fmpz_mat(np.concatenate(ps).tolist());r=M.rank()
        if r<16 and kind in 'Sx':
            ps=[formula(p,kind,t,0),formula(-3*p,kind,z,1)]
            M=fmpz_mat(np.concatenate(ps).tolist());r=M.rank()
        assert r==16,(kind,r)
        N=M.transpose().rref()[0];cols=[]
        # FLINT's integer RREF is fraction free. Identify an independent 16-column minor directly via the rational RREF.
        from flint import fmpq_mat
        rr,rank=fmpq_mat(M).rref();cols=[next(j for j in range(32) if rr[i,j]) for i in range(rank)]
        minor=fmpz_mat([[M[i,j] for j in cols] for i in range(16)]).det();assert minor
        data.append(dict(kind=kind,rank=r,minor=str(minor),columns=cols))
    return data
def patterns(n,h):
    # h is the number of fermions among the complementary fixed hard pair (0 or 2).
    a=max(2,n-5);b=n-a;out={}
    for f in range(h,n+1,2):
        choices=[]
        for k in range(a-1):
            need=f-h-k
            if need<0 or need>b:break
            choices.append(dict(other_in_small_group=k,odd_in_large_group=need,
                prescribed_large_group_slots=list(range(a,a+need))))
        else:out[f]=choices
    return out
def main():
    controls();st=perf_counter();cert=algebra();hs=hard()
    print(json.dumps(dict(two_fixed_minor_count=len(cert),exterior_minors=cert,collinear_hard_pairs=hs,
        schedules={n:{'hard_bosons':patterns(n,0),'hard_gravitini':patterns(n,2)} for n in range(4,11)},
        seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
