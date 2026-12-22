"""Check the single-normal-derivative Einstein Hessian between two longitudinal metric waves."""
from itertools import product
from time import process_time
import json,sys
from price_root_profiles import COST,A,check_stop
sys.path.insert(0,str(A))
from A0021_einstein_packet import Einstein,IDX,U,V
from A0021_fixture import eta,dual,dot,np
from bench_b21_join import single_core

def main():
    check_stop();single_core();st=process_time();B=np.eye(11,dtype=np.int64)
    ps=[B[0]+B[5]+B[1],2*B[1]-B[6]+B[2],B[2]+2*B[7]+B[3],B[3]+B[8]-B[0]]
    hs0=[np.outer(B[k],B[k]) for k in (4,4,9,9)]
    # The second off-shell metric configuration spans neutral, charged and traceful tensors.
    hs1=[np.outer(B[i],B[j])+np.outer(B[j],B[i]) for i,j in ((4,0),(9,1),(3,8),(7,4))]
    checks=nonzero=active=0
    for hs in (hs0,hs1):
        E=Einstein(hs,ps)
        for j in (4,9):
            check_stop();n=B[j];left=[np.outer(n,y)+np.outer(y,n) for y in B]
            for t in (0*n,B[0]-2*B[2]+B[6]):
                P=E.response(t+n,15);N=E.response(t-n,15)
                for s in range(16):
                    Q=P[s]-N[s];nonzero+=np.count_nonzero(Q)
                    for v in left:
                        K=np.einsum('v,vij->ij',v[U,V],Q);active+=np.count_nonzero(K)
                        for w in left:assert not np.sum(K*w);checks+=1
    assert nonzero and active
    out=dict(exact_bilinear_zero_tests=checks,other_first_order_components=int(nonzero),nonzero_single_longitudinal_components=int(active),
             offshell_metric_backgrounds=2,tangent_virtual_offsets=2,normal_signs=2,cpu_s=process_time()-st)
    check_stop();(COST/'normal-subprincipal.json').write_text(json.dumps(out)+'\n','ascii');print(out,flush=True)
if __name__=='__main__':main()
