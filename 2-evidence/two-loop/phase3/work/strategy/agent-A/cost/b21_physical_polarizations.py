"""Physical independent variations of the right bare spin wave at the archived rank-six site."""
from math import gcd
from time import process_time
import json,sys
from price_root_profiles import COST,A,WORKSPACE,read,check_stop
sys.path.insert(0,str(A))
import physical_gravitino_cut
from A0022_seven_bosons import E,physical,free,np,dot,dual,eta,swap_spin
from flint import fmpq_mat

def main():
    start=process_time();path=WORKSPACE/'loop'/'two-loop-B'/'work';site=read(path/'B21-site.json')
    waves=[]
    for j in range(2):
        p=np.asarray(site['momenta'][7+j],dtype=np.int64);t=next(z for z in E if dot(p,z))
        T,unused,d=physical(p,t)
        if j:T=swap_spin(T)
        def wt(i,k):
            l,s=divmod(int(i),32);return 2*(int(l==k)-int(l==dual[k]))+1-2*((s>>k)&1)
        normal,side=site['twice_charges'][7+j]
        keep=[a for a in range(T.shape[1]) if all(wt(i,2)==side for i in np.flatnonzero(T[:,a]))]
        B=T[:,keep].copy();old=np.zeros(352,np.int64)
        for i,v in site['spin_waves'][j]:old[i]=v
        assert fmpq_mat(B.tolist()).rank()==len(keep)==fmpq_mat(np.column_stack([B,old]).tolist()).rank()
        rng=np.random.default_rng(21937+j);D=np.eye(len(keep),dtype=np.int64)
        for shift in (1,3,5):
            for col in range(len(keep)):D[:,col]+=int(rng.choice([-1,1]))*D[:,(col+shift)%len(keep)]
        assert abs(int(fmpq_mat(D.tolist()).det()))==1
        C=B@D
        for z in range(len(keep)):
            B[:,z]//=gcd(*map(int,B[:,z]));C[:,z]//=gcd(*map(int,C[:,z]))
        assert fmpq_mat(C.tolist()).rank()==len(keep)
        a=np.column_stack([old,B,C]);_,g,_,_=free();slash=sum((int(x)*z for x,z in zip(p,g) if x),start=0*g[0])
        for v in a.T:
            V=v.reshape(11,32);assert all(wt(i,4)==normal and wt(i,2)==side for i in np.flatnonzero(v))
            assert not np.any(np.stack([slash@u for u in V])) and not np.any(sum(g[k]@V[k] for k in range(11)))
            assert not np.any((eta@p)@V) and not np.any((eta@t)@V)
        name=f'b21-right-spin-bank-{j}.txt'
        check_stop();(COST/name).write_text('\n'.join(' '.join(map(str,v)) for v in a.T)+'\n','ascii')
        waves.append(dict(leg=7+j,rank=len(keep),charges=[normal,side],sparse_nz=np.count_nonzero(B,axis=0).tolist(),
                          mixed_nz=np.count_nonzero(C,axis=0).tolist(),bank=name))
    check_stop();(COST/'b21-right-spin-banks.json').write_text(json.dumps(dict(waves=waves,cpu_s=process_time()-start),separators=(',',':'))+'\n','ascii')
    print([(z['leg'],z['rank'],min(z['sparse_nz']),max(z['mixed_nz'])) for z in waves])
if __name__=='__main__':main()
