"""Fast, exact replay of the completed cubic algebraic complex certificate.

This verifies all saved coordinate identities and ranks. Regenerating the
tensor evaluations is a separate, slower step documented in START_HERE.
"""
from pathlib import Path
from fractions import Fraction as F
import numpy as np,json,time
import secondary_exact as e
root=Path(__file__).parent

def modrank(A,p=2147483629):
    M=np.array([[int(F(v).numerator)*pow(F(v).denominator,-1,p)%p for v in row] for row in A],dtype=np.int64)
    k=0
    for j in range(M.shape[1]):
        found=np.flatnonzero(M[k:,j])
        if not len(found):continue
        i=k+int(found[0]);M[[i,k]]=M[[k,i]];M[k,j:]=M[k,j:]*pow(int(M[k,j]),-1,p)%p
        if k+1<len(M):M[k+1:,j:]=(M[k+1:,j:]-M[k+1:,j,None]*M[None,k,j:])%p
        k+=1
        if k==len(M):break
    return k

def main():
    start=time.time();meta=json.loads((root/'algebraic_cubic_complex_certificate.json').read_text(encoding='utf-8'))
    a=np.load(root/'algebraic_cubic_complex_certificate.npz')
    G=np.array([[F(z) for z in row] for row in meta['gauge_matrix']],dtype=object)
    Q=np.array([[F(z) for z in row] for row in meta['Q_matrix']],dtype=object)
    assert G.shape==(84,82) and Q.shape==(27,84)
    assert np.array_equal(a['g04_evaluation'].T.astype(object)@G,a['gauge_evaluation'].T)
    assert np.array_equal(a['target_evaluation'].T.astype(object)@Q,a['Q_evaluation'].T)
    assert modrank(a['g04_evaluation'])==84 and modrank(a['target_evaluation'])==27
    assert not np.any(Q@G)
    assert len(e.basis_rows(Q))==25 and len(e.basis_rows(G.T))==58
    gen=np.array([F(meta['generator'].get(str(i),'0')) for i in range(84)],dtype=object)
    ell=np.array([F(meta['dual_functional'].get(str(i),'0')) for i in range(84)],dtype=object)
    assert not np.any(Q@gen) and not np.any(ell@G) and ell@gen==1
    assert np.count_nonzero(gen)==1 and gen[32]==1
    for name,dimension in [('fw_rho_gauge_domain_certificate',39),('rho3_gauge_domain_certificate',43)]:
        arr=np.load(root/(name+'.npz'));values=arr['values'] if 'values' in arr.files else arr['domain_values']
        assert modrank(values)==dimension
    assert modrank(np.load(root/'g04_fw2_gauge_image.npz')['values'])==14
    report={'status':'PASS','evaluation_ranks':[84,27],'gauge_domain_ranks':[39,43],
            'Q_rank':25,'gauge_rank':58,'cohomology_dimension':1,
            'all_saved_coordinate_identities_exact':True,'QG_exactly_zero':True,
            'generator_closed_nonexact':True,'FW2_gauge_projection_rank':14,
            'seconds':time.time()-start,'scope':'Restricted algebraic cubic complex only.'}
    (root/'replay_cubic_certificate.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(report)
if __name__=='__main__':main()
