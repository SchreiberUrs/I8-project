"""Extended exact necessary tests; no completeness claim for all F rho^2.

Factor the spinor-linear rho tensor into a gamma row and an antisymmetric
pair-inclusion tensor, avoiding enormous dense mixed gamma-rho maps.
"""
import full_deformation_probe as p
import secondary_exact as e
from extended_cycle_patterns import enumerate_patterns
import numpy as np
from fractions import Fraction as Fr
from itertools import combinations,permutations
from math import lcm
from pathlib import Path
import json,time

scale=lcm(*(Fr(x).denominator for x in p.Dr.flat))
pair=np.zeros((11,11,55),dtype=np.int64)
for k,(a,b) in enumerate(e.pairs):pair[a,b,k]=1;pair[b,a,k]=-1
gammas={}
bilinears={}
def gamma_row(rank):
    if rank not in gammas:
        arr=np.zeros((11,)*rank+(32,),dtype=np.int64)
        for inds in combinations(range(11),rank):
            row=e.s@e.CC@e.gm(inds)
            for seq in permutations(inds):arr[seq]=e.sign(seq)*row
        gammas[rank]=arr
    return gammas[rank]
def bilinear(rank):
    if rank not in bilinears:bilinears[rank]=gamma_row(rank)@e.s
    return bilinears[rank]

def metric_inputs(labels,arrays):
    seen=set();out=[]
    for labs,arr in zip(labels,arrays):
        arr=arr.copy()
        for j,letter in enumerate(labs):
            if letter in seen or letter in 'PS':continue
            seen.add(letter);shape=[1]*arr.ndim;shape[j]=11
            arr*=e.eta.reshape(shape)
        out.append(arr)
    return out

families=[(2,1,0),(5,0,0),(2,3,0),(2,2,1)]
patterns=[x for family in families for x in enumerate_patterns(*family)]

def maps(D):
    scaled=np.array(D*scale,dtype=np.int64)
    dg={}
    for rank in {x for _,r,t in families for x in (r,t)}:
        dg[rank]=np.tensordot(gamma_row(rank),scaled,axes=([-1],[-1]))
    out=[]
    for n,item in enumerate(patterns):
        pp,r,t=item['ranks'];b,f,g,h,j,k=item['blocks']
        labels1=[b,f,g+h,j+'S',k+'P']
        labels2=[b,f,g+'S',h+'P',j+k]
        arr1=metric_inputs(labels1,[bilinear(pp),p.F,dg[r],gamma_row(t),pair])
        arr2=metric_inputs(labels2,[bilinear(pp),p.F,gamma_row(r),pair,dg[t]])
        # Binary64 BLAS is exact here: every multiplication and every partial
        # sum is an integer with the following conservative absolute bound.
        # P and S are output labels; only vector labels are ever summed.
        def contract(labels,arrays):
            dummy=set(''.join(labels))-set('aPS')
            bound=11**len(dummy)
            for arr in arrays:bound*=int(np.max(np.abs(arr)))
            assert bound<2**52, ('exact-integer BLAS bound',bound)
            answer=np.einsum(','.join(labels)+'->aPS',
                             *(a.astype(np.float64) for a in arrays),optimize=('optimal',1000000))
            assert np.all(answer==np.rint(answer))
            assert np.max(np.abs(answer))<=bound
            return answer.astype(np.int64)
        out1=contract(labels1,arr1)
        out2=contract(labels2,arr2)
        out.append(p.U@(out1-out2).reshape(11,1760))
        if n%30==0:print('map',n,'/',len(patterns),flush=True)
    return out

def main():
    start=time.time();zmaps=maps(p.Dr)
    np.savez_compressed(Path(__file__).with_name('extended_cycle_maps.npz'),maps=np.array(zmaps))
    residuals=[[e.reduce(e.sparse(row),p.combined)[0] for row in z] for z in zmaps]
    conditions=[];targets=[]
    for a in range(11):
        for j in sorted(set().union(*(set(rows[a]) for rows in residuals))):
            conditions.append([rows[a].get(j,Fr(0)) for rows in residuals]);targets.append(Fr(0))
    values=np.array([z@p.rvec for z in zmaps]).T
    for a in range(11):
        conditions.append(list(values[a]));targets.append(Fr(768*scale if a in (8,9) else 0))
    offset=0;results=[]
    for family in families:
        count=len(enumerate_patterns(*family));offset+=count
        matrix=[row[:offset] for row in conditions]
        rank=len(e.basis_rows(matrix));aug=e.basis_rows([row+[v] for row,v in zip(matrix,targets)])
        results.append({'through_family':family,'columns':offset,'rank':rank,'augmented_rank':len(aug)})
        print(results[-1],flush=True)
        if len(aug)>rank:
            dual=aug[offset][1]
            assert all(sum(v*matrix[i][j] for i,v in dual.items())==0 for j in range(offset))
            assert sum(v*targets[i] for i,v in dual.items())==1
            results[-1]['dual']={str(i):str(v) for i,v in dual.items()}
    report={'scope':'Four specified metric-contraction families only, at the conformally flat witness; arbitrary algebraic F^4 primitive also allowed',
            'patterns':patterns,'results':results,'scale':scale,'rows':len(conditions),
            'conditions':[[str(x) for x in row] for row in conditions],
            'targets':list(map(str,targets)),'elapsed_seconds':time.time()-start}
    Path(__file__).with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n')
    print('finished',time.time()-start,flush=True)

if __name__=='__main__':main()
