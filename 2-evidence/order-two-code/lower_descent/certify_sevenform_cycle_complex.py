"""Exact coordinate audit of the complete leading seven-form cycle complex.

Positive evaluation ranks certify bases against independent character bounds.
Closure evaluation ranks are lower bounds unless explicitly closed by an
independent universal identity. Coordinates use rational characteristic zero.
"""
from pathlib import Path
from fractions import Fraction as F
import json,time,numpy as np
import secondary_exact as e
from replay_cubic_certificate import modrank
root=Path(__file__).parent
sectors=[('Frho2',62),('F2W',11),('F2DF',28)]

def minor_witness(A,p=2147483629):
    M=np.array(A,dtype=np.int64)%p;ids=list(range(len(M)));rows=[];cols=[];k=0
    for j in range(M.shape[1]):
        found=np.flatnonzero(M[k:,j])
        if not len(found):continue
        i=k+int(found[0]);M[[i,k]]=M[[k,i]];ids[i],ids[k]=ids[k],ids[i]
        rows.append(ids[k]);cols.append(j)
        M[k,j:]=M[k,j:]*pow(int(M[k,j]),-1,p)%p
        if k+1<len(M):M[k+1:,j:]=(M[k+1:,j:]-M[k+1:,j,None]*M[None,k,j:])%p
        k+=1
        if k==len(M):break
    N=np.array(A[np.ix_(rows,cols)],dtype=np.int64)%p;det=1
    for j in range(k):
        i=j+int(np.flatnonzero(N[j:,j])[0])
        if i!=j:N[[i,j]]=N[[j,i]];det=-det
        pivot=int(N[j,j]);det=det*pivot%p
        N[j,j:]=N[j,j:]*pow(pivot,-1,p)%p
        if j+1<k:N[j+1:,j:]=(N[j+1:,j:]-N[j+1:,j,None]*N[None,j,j:])%p
    assert det
    return {'domain_columns':rows,'evaluation_rows':cols,'prime':p,'determinant_mod_prime':int(det),'size':k}

def main():
    start=time.time();a=np.load(root/'sevenform_gauge_values.npz');gg=[];zz=[];qq=[];reports={}
    for k,(sector,dim) in enumerate(sectors):
        p=root/('sevenform_'+sector+'_basis.npz')
        if not p.exists():continue
        E=np.load(p)['values'].reshape(-1,48*11)
        if len(E)!=dim:continue
        cache=root/('sevenform_'+sector+'_coordinates.json')
        if cache.exists():rep=json.loads(cache.read_text())
        else:
            basis=e.basis_rows(E);assert len(basis)==dim
            targets=list(a['values'][:,k].reshape(31,-1))+[a['Z'].reshape(-1) if k==0 else np.zeros(48*11,dtype=np.int64)]
            coords=[]
            for j,v in enumerate(targets):
                rem,co=e.reduce(e.sparse(v),basis,True);assert not rem,(sector,j,len(rem))
                out=np.array([co.get(i,F(0)) for i in range(dim)],dtype=object)
                assert np.array_equal(out@E.astype(object),v)
                coords.append(list(map(str,out)))
            rep={'sector':sector,'dimension':dim,'all_coordinate_identities_exact':True,'gauge_coordinates':coords[:31],'Z_coordinates':coords[31]}
            cache.write_text(json.dumps(rep,indent=2));print('coordinates PASS',sector,time.time()-start,flush=True)
        G=np.array([[F(z) for z in row] for row in rep['gauge_coordinates']],dtype=object).T
        Z=np.array([F(z) for z in rep['Z_coordinates']],dtype=object)
        assert modrank(E)==dim
        assert np.array_equal(E.T.astype(object)@G,a['values'][:,k].reshape(31,-1).T)
        assert np.array_equal(E.T.astype(object)@Z,a['Z'].reshape(-1) if k==0 else np.zeros(48*11,dtype=np.int64))
        gg.append(G);zz.append(Z);reports[sector]={'dimension':dim,'coordinates_exact':True}
        cp=root/('sevenform_'+sector+'_closure.npz')
        if cp.exists():
            Q=np.load(cp)['values']
            if len(Q)==dim:qq.append(Q.reshape(dim,-1).T)
    report={'status':'PARTIAL_COORDINATES','sectors':reports,'seconds':time.time()-start}
    if len(gg)==3:
        G=np.concatenate(gg);Z=np.concatenate(zz);gb=e.basis_rows(G.T);rg=len(gb);rz=len(e.basis_rows(np.vstack([G.T,Z])))
        report.update(gauge_rank_exact=rg,gauge_plus_Z_rank_exact=rz,Z_nonexact=rz>rg)
        ell=np.zeros(101,dtype=object)
        if rz>rg:
            residual,_=e.reduce(e.sparse(Z),gb);p=min(residual)
            ell=np.array([e.reduce({j:F(1)},gb)[0].get(p,F(0))/residual[p] for j in range(101)],dtype=object)
            assert not np.any(ell@G);assert ell@Z==1
            report['nonexact_dual_functional']={str(i):str(v) for i,v in enumerate(ell) if v}
        if len(qq)==3:
            Q=np.concatenate(qq,axis=1);qg=Q.astype(object)@G;qz=Q.astype(object)@Z
            assert not np.any(qg);assert not np.any(qz)
            rq=modrank(Q.T);report.update(status='EXACT_COORDINATES_AND_CLOSURE_RANK',closure_rank_lower_bound=rq,cohomology_dimension_upper_bound=101-rg-rq,QG_evaluations_zero=True,QZ_evaluations_zero=True)
            report['closure_minor']=minor_witness(Q.T);assert report['closure_minor']['size']==rq
            np.savez_compressed(root/'sevenform_cycle_certificate.npz',closure_evaluations=Q,gauge=np.array([[str(v) for v in row] for row in G]),Z=np.array(list(map(str,Z))),dual=np.array(list(map(str,ell))))
        report['seconds']=time.time()-start
    (root/'sevenform_cycle_certificate.json').write_text(json.dumps(report,indent=2));print(report,flush=True)
if __name__=='__main__':main()
