"""Differentiate each of the four explicit vielbein columns and independently trace directed ghost loops."""
import argparse
from functools import cache
from B21_common import WORK,controls,record,timing,perf_counter,json
from B21_fp_inputs import geometry_pair
from B21_fp_periods import keys
from B21_fp_cubic import OPEN
from B21_cartesian_check import read_chosen
from B21_frame import base,geometry
from B21_hessian import subsets,dual
from B21_kernels import C4,M4,EYE,dC
from A0012_unmarked_sunset import gamma4
from A0012_physical_kernels import free
from A0022_boson_tree import exterior,accum
from flint import fmpq,fmpz_mat
import numpy as np

def columns(fr,dB,f):
    pv={m:({0:fmpq(1)} if not m else {}) for m in range(128)}
    dp={m:{} for m in range(128)}
    for axis in C4[f]:
        pure=[{1<<a:fr.B[m][a,axis] for a in range(11) if fr.B[m][a,axis]} for m in range(128)]
        diff=[{1<<a:dB[m][a,axis] for a in range(11) if dB[m][a,axis]} for m in range(128)]
        new={};delta={}
        for m in range(128):
            z={};dz={}
            for s in subsets(m):
                t=m^s
                if pv[s] and pure[t]:accum(z,exterior(pv[s],pure[t]))
                if dp[s] and pure[t]:accum(dz,exterior(dp[s],pure[t]))
                if pv[s] and diff[t]:accum(dz,exterior(pv[s],diff[t]))
            new[m]=z;delta[m]=dz
        pv,dp=new,delta
    return pv,dp

def main(verify):
    tic=perf_counter();controls();bg=base();fr=geometry(bg);X,dB,dE=geometry_pair(bg,fr)
    receipt=json.loads((WORK/'B21-directed-fp-cubic-pair.json').read_bytes())
    gs=[g.toarray().astype(np.int64) for g in free()[1]]
    @cache
    def blade(f):return gamma4(f).toarray().astype(np.int64)
    @cache
    def component(v,a,mask,r,c):
        col=-(gs[dual[a]]@blade(mask)[:,c])
        if mask&(1<<a):col+=3*(-1)**((mask%(1<<a)).bit_count())*blade(mask^(1<<a))[:,c]
        return int(gs[v][r]@col)
    @cache
    def form(f):return columns(fr,dB,f)
    @cache
    def frame_terms(phase,m):
        A=(fr.E,dE)[phase][m]
        return [(v,a,A[v,a]) for v in range(11) for a in range(11) if A[v,a]]
    coordinates=[]
    for side,m,f,ix,num,den in receipt['stripped_symbol_coordinate_holdouts']:
        controls();r,c=divmod(ix,32);q=fmpq(0);p,d=form(f)
        for s in subsets(m):
            for fr_phase,forms in ([(0,p)] if not side else [(1,p),(0,d)]):
                for v,a,e in frame_terms(fr_phase,s):
                    for blade_mask,val in forms[m^s].items():
                        z=component(v,a,blade_mask,r,c)
                        if z:q+=z*e*val
        assert q==fmpq(num,den) and q,(side,m,f,ix,q,num,den)
        coordinates.append([side,m,f,ix,str(q)])
    test=receipt['raw_Cartesian_contraction_holdouts'];ids={i for m,_,_,_ in test for i in (2*m+1,2*(127^m))}
    data=read_chosen(OPEN,[330]*256,ids);C=free()[0].tocoo();axes=keys()
    g=[fmpz_mat(m.tolist()) for m in gs]
    @cache
    def mat(mask,f):
        row=data[mask][1][f];z=[0]*1024
        for j,v in row.items():z[j]=v
        return fmpz_mat(32,32,z)
    contractions=[]
    for m,ix,num,den in test:
        controls();i,j,a,b=axes[ix];d1=dC(EYE[i]).tocsc();d2=dC(EYE[j]).tocsc()
        ll=2*m+1;rr=2*(127^m);value=0
        for u,v,sg in zip(C.row,C.col,C.data):
            for p in range(d1.indptr[u],d1.indptr[u+1]):
                for t in range(d2.indptr[v],d2.indptr[v+1]):
                    x=mat(ll,int(d1.indices[p]));y=mat(rr,int(d2.indices[t]))
                    if x and y:
                        z=x*g[a]*y*g[b]
                        value+=int(sg*d1.data[p]*d2.data[t])*sum(z[k,k] for k in range(32))
        ans=fmpq(value,data[ll][0]*data[rr][0]);assert ans==fmpq(num,den) and ans
        contractions.append([m,axes[ix],str(ans)])
    assert len(coordinates)>=12 and contractions
    res=dict(full_four_column_frame_checks=coordinates,independent_dense_Clifford_trace_checks=contractions,
        signs='One numerator follows the directed ghost arrow against its outgoing momentum. Direct traces here use both outgoing axes before applying that sign. The second minus comes from the differentiated real form at the other endpoint.')
    print(record('fp-cubic-check',res,verify),len(coordinates),len(contractions),flush=True)
    timing('fp-cubic-check',dict(wall_seconds=perf_counter()-tic),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)

