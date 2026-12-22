"""Check the two normal coefficients of the de Donder vector ghost, including its all-quantum cubic."""
from itertools import combinations_with_replacement
from time import process_time
import json,sys
from price_root_profiles import COST,A,check_stop
sys.path.insert(0,str(A))
from A0021_fixture import eta,np,dual,mom8
from A0021_metric_packet import Vghost
from bench_b21_join import single_core

def direct(q,p,h):
    """Twice the Fourier symbol of F_flat applied to Lie_b h, retaining its full trace."""
    r=q+p;g=h@eta;cols=[]
    for b in np.eye(11,dtype=np.int64):
        t=int(p@eta@b)*h+np.outer(q,g@b)+np.outer(g@b,q)
        cols.append(2*t@eta@r-int(np.trace(t@eta))*r)
    return np.stack(cols,axis=1)

def expanded(q,p,h):
    r=q+p;g=h@eta
    return np.outer(2*g@r-int(np.trace(g))*r,p@eta)+2*int(q@eta@r)*g+2*np.outer(q,p@eta@g)-2*np.outer(p,q@eta@g)

def main():
    check_stop();single_core();st=process_time();E=np.eye(11,dtype=np.int64);raw=[];weights=[2 if i==4 else -2 if i==9 else 0 for i in range(11)]
    for i,j in combinations_with_replacement(range(11),2):
        h=np.outer(E[i],E[j]);raw.append((weights[i]+weights[j],h+h.T))
    _,ps,_=mom8();ps=[ps[0],ps[3],ps[0]+ps[3],E[0]+2*E[5]+E[10]]
    assert any(int(p@eta@p) for p in ps)
    q=E[1]-2*E[3]+3*E[8]+E[10];tot=first=near=near2=rawtail=cubic=cubic_near=hist=0
    for p in ps:
        for wt,h in raw:
            if tot%1000==0:check_stop()
            B=direct(q,p,h);assert np.array_equal(B,expanded(q,p,h));tt=not np.any(h@eta@p) and not np.trace(h@eta)
            if tt:assert np.array_equal(B,2*Vghost(q,p,h));hist+=1
            for ix in (4,9):
                n=E[ix];P=direct(q+n,p,h);M=direct(q-n,p,h);assert np.array_equal(P+M,2*B);tot+=B.size
                f=eta@(P-M);near+=np.count_nonzero(f)
                sub=f[np.ix_([4,9],[4,9])]
                # A flat de Donder current also has this zero, but only singleton on-shell metrics receive the extra test.
                if tt:assert not np.any(sub);first+=sub.size
                else:rawtail+=np.count_nonzero(sub)
                Z=eta@direct(2*n,3*n,h)
                F=np.outer(eta@(2*h@eta@n-int(np.trace(h@eta))*n),n@eta)*15
                assert np.array_equal(Z,F)
                for i,a in enumerate(weights):
                    for j,b in enumerate(weights):
                        total=wt+a+b
                        if total!=-(weights[ix]*2):continue
                        if a*total<=0 and b*total<=0:assert Z[i,j]==0;cubic+=1
                        else:cubic_near+=int(Z[i,j]!=0)
                near2+=np.count_nonzero(Z)
    assert first and near and rawtail and cubic and cubic_near and hist
    out=dict(arbitrary_offshell_quadratic_zeros=tot,transverse_two_normal_linear_zeros=first,
        nonzero_other_linear=int(near),unrestricted_two_normal_nonzero=int(rawtail),archived_TT_matrix_checks=hist,
        cubic_forced_zero_entries=cubic,cubic_allowed_nonzero=cubic_near,cubic_all_nonzero=int(near2),cpu_s=process_time()-st)
    check_stop();(COST/'vector-ghost-ward.json').write_text(json.dumps(out)+'\n','ascii');print(out,flush=True)
if __name__=='__main__':main()
