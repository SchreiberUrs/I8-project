"""Literal principal symbols on four independent, off-shell tangent metric roots."""
from itertools import product
from time import process_time
import json,sys
from price_root_profiles import A,COST,check_stop
sys.path.insert(0,str(A))
from A0021_einstein_packet import Einstein,IDX,U,V
from A0021_fermion_packet import spin_geometry,principal,clean,zero32,subs
from A0021_metric_packet import tensor
from A0021_fixture import eta,dual,dot,np
from bench_b21_join import single_core

def main():
    single_core();check_stop();tic=process_time();B=np.eye(11,dtype=np.int64);u,v=B[4],B[9]
    hs=[np.outer(z,z) for z in (u,u,v,v)]
    ps=[B[0]+B[5]+B[1],2*B[1]-B[6]+B[2],B[2]+2*B[7]+B[3],B[3]+B[8]-B[0]]
    masses=[dot(p,p) for p in ps];assert all(masses)
    assert all(not np.any(h@eta@p) and not np.trace(h@eta) for h in hs for p in ps)
    E=Einstein(hs,ps);Z=E.response(0*u,15);symbols=entries=nongauge=rs_nonzeros=kernel_entries=0
    P,sc,g,spin,omd,geo=spin_geometry(E);D,den=principal(E,P,sc,g)
    charges=(4,4,-4,-4);gh=[]
    for s in range(1,16):
        O=clean(sum((g[m]@spin[s,m] for m in range(11) if spin[s,m].nnz),start=zero32))
        q=sum(charges[i] for i in range(4) if s>>i&1)
        if (s&(s-1)==0 or abs(q)>2):assert not O.nnz
        if O.nnz:gh.append([s,q,O.nnz])
    assert gh
    for j in (4,9):
        check_stop();k=B[j];pos=E.response(k,15);neg=E.response(-k,15)
        for s in range(16):
            Q=pos[s]+neg[s]-2*Z[s]
            for z in B:
                # One open symmetric covariant polarization is k (x) z.
                K=np.outer(k,z)+np.outer(z,k);val=np.einsum('v,vij->ij',K[U,V],Q)
                assert not np.any(val)
                assert not np.any(np.einsum('vij,ij->v',Q,K))
                entries+=val.size+len(Q)
            nongauge+=np.count_nonzero(Q);symbols+=1
            R=D.get((s,j))
            if R is not None:
                assert not R[32*j:32*(j+1),:].nnz
                assert not R[:,32*dual[j]:32*(dual[j]+1)].nnz
                kernel_entries+=2*32*352;rs_nonzeros+=R.nnz
    cnt=0
    for s in (3,12):
        X,d=tensor(s,hs);assert not X.nnz;cnt+=X.shape[0]*X.shape[1]
        for j in range(11):assert not D.get((s,j),zero32).nnz
        from scipy.sparse import eye,kron,csr_matrix
        corr=csr_matrix((352,352),dtype=np.int64)
        for t in subs(s):
            for j in range(11):
                if (t,j) in D and spin[s^t,j].nnz:corr+=D[t,j]@kron(eye(11,format='csr',dtype=np.int64),spin[s^t,j],format='csr')
        assert not clean(corr).nnz
    assert nongauge and rs_nonzeros
    rec=dict(offshell_masses=masses,metric_principal_symbols=symbols,longitudinal_zero_components=entries,
             nonzero_neighbouring_metric_components=int(nongauge),rs_zero_components_on_present_blocks=kernel_entries,
             nonzero_neighbouring_RS_components=int(rs_nonzeros),spin_clifford_checks=geo,spin_ghost_nonzero=gh,
             same_sign_Maxwell_zero_entries=cnt,same_sign_RS_derivative_and_connection_tests=2,cpu_s=process_time()-tic)
    check_stop();(COST/'normal-symbol-controls.json').write_text(json.dumps(rec)+'\n','ascii');print(rec,flush=True)
if __name__=='__main__':main()
