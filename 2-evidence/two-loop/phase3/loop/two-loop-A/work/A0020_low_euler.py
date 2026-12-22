"""All 583 off-shell basis tensors on a non-axis momentum, in split conventions."""
from itertools import combinations,combinations_with_replacement
from time import perf_counter
import json
import physical_gravitino_cut
import numpy as np
from A0012_top_waves import G
from A0019_upper_tensor import DUAL,mod,PRIME
from A0013_angular_transfer import controls
def main():
    st=perf_counter();controls();P=PRIME;I=np.eye(11,dtype=np.int64);metric=I[DUAL]
    p=np.array([2,1,0,3,2,1,2,1,-1,3,0],dtype=np.int64)
    sq=int(p@p[DUAL])%P;inv=pow(sq,-1,P)
    T=(I-np.outer(p,p[DUAL])*inv)%P;Gt=T@metric%P
    assert np.array_equal(T@T%P,T) and not np.any(T@p%P)
    count={}
    for i,j in combinations_with_replacement(range(11),2):
        h=np.zeros((11,11),dtype=np.int64);h[i,j]=h[j,i]=1
        tr=int((metric*h).sum())%P;d=h@p[DUAL]%P
        e=(sq*h-np.outer(p,d)-np.outer(d,p)+np.outer(p,p)*tr+metric*(int(p[DUAL]@d)-sq*tr))%P
        et=int((metric*e).sum())%P
        got=(e-Gt*(et*pow(9,-1,P)%P))*inv%P
        assert np.array_equal(got,T@h%P@T.T%P)
    count['metric']=66
    ix=list(combinations(range(11),3));jx=list(combinations(range(11),2))
    wd=np.zeros((len(ix),len(jx)),dtype=np.int64);ct=np.zeros((len(jx),len(ix)),dtype=np.int64)
    for k,row in enumerate(ix):
        for u,i in enumerate(row):
            j=jx.index(row[:u]+row[u+1:]);wd[k,j]=(-1)**u*p[i];ct[j,k]=(-1)**u*p[DUAL[i]]
    longitudinal=wd@ct%P;E=(sq*np.eye(len(ix),dtype=np.int64)-longitudinal)%P
    assert not np.any(E@wd%P)
    for j,r in enumerate(ix):
        a,b,c=[T[:,u] for u in r]
        minor=np.array([a[i]*(b[k]*c[l]%P-b[l]*c[k]%P)+a[k]*(b[l]*c[i]%P-b[i]*c[l]%P)+a[l]*(b[i]*c[k]%P-b[k]*c[i]%P) for i,k,l in ix],dtype=np.int64)%P
        assert np.array_equal(E[:,j]*inv%P,minor)
    count['three_form']=165
    gam=np.zeros((11,32,32),dtype=np.int64)
    for i in range(11):
        for m in range(32):
            for k,v in G['gamma'](i,{m:1}).items():gam[i,k,m]=mod(v)
    sl=sum(p[i]*gam[i] for i in range(11))%P
    assert np.array_equal(sl@sl%P,(sq*np.eye(32,dtype=np.int64))%P)
    X=np.eye(352,dtype=np.int64).reshape(11,32,352)
    trace=lambda u:sum(g@v%P for g,v in zip(gam,u))%P
    chi=trace(X);px=sum(p[DUAL[i]]*X[i] for i in range(11))%P
    E=np.array([(gam[DUAL[i]]@sl%P@chi-p[i]*chi+sl@X[i]-gam[DUAL[i]]@px)%P for i in range(11)])
    assert not np.any(sum(p[DUAL[i]]*E[i] for i in range(11))%P)
    Y=np.array([sl@v%P*inv%P for v in E]);cy=trace(Y)
    transverse_gam=(gam[DUAL]-p[:,None,None]*inv%P*sl)%P
    got=np.array([(v-(g@cy%P)*pow(9,-1,P))%P for v,g in zip(Y,transverse_gam)])
    assert np.array_equal(got,(T@X.reshape(11,-1)%P).reshape(11,32,352))
    count['vector_spinor']=352
    print(json.dumps(dict(prime=P,momentum=list(map(int,p)),square=sq,nonaxis_projector_checks=count,total=sum(count.values()),
        homogeneous_quadratic_derivatives=[20,19],quadratic_common_square_lower_bound=6,
        maximum_cubic_momenta_without_mutual_pairing={'bosonic':11,'two_spinors':9},
        seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
