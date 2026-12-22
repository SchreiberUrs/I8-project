"""Replay 31-node transport using real 11-index polarizations on all 12 slopes."""
from fractions import Fraction as Q
from math import prod
from time import perf_counter
import json
from A0019_upper_tensor import (PRIME,ROOT,upper_rows,waves,mod,DUAL,dense,tensor,
                              full,push,find_operator,evaluate,np,controls)
def replay(z,xs,op,row):
    ps,fs,normal,b,m=z
    F=[tensor(f) for f in fs];mom=[dense(p) for p in ps]
    B=np.array([mom[i] for i in (0,2,4,5,8)]).T
    a=B@np.array(row['a'],dtype=np.int64)%PRIME;bvec=B@np.array(row['b'],dtype=np.int64)%PRIME
    K=(np.outer(a,bvec[DUAL])-np.outer(bvec,a[DUAL]))%PRIME
    delta=mod(Q(row['delta']));K2=K@K%PRIME
    assert not np.any((K2@K+delta*K)%PRIME)
    n=[dense(normal(x)) for x in xs]
    assert all(not np.any(K@q%PRIME) for q in n)
    zz=[full((mom,F,b,m),q,op) for q in n]
    nodes=row['nodes'];nums=[];rot=set(row['split'])
    for w in nodes:
        d=(1+delta*w*w)%PRIME
        g=(np.eye(11,dtype=np.int64)+ (2*w*pow(d,-1,PRIME)%PRIME)*((K+w*K2)%PRIME))%PRIME
        assert np.array_equal((g[DUAL,:].T@g)%PRIME,np.eye(11,dtype=np.int64)[DUAL,:])
        pp=[g@v%PRIME if j in rot else v for j,v in enumerate(mom)]
        ff=[push(f,g) if j in rot else f for j,f in enumerate(F)]
        assert not np.any(sum(pp)%PRIME) and all(int(v@v[DUAL])%PRIME==0 for v in pp)
        nums.append([pow(d,15,PRIME)*full((pp,ff,b,m),v,op)%PRIME for v in n])
    PW=prod(nodes)%PRIME;l=[PW*pow(w*prod(v-w for v in nodes if v!=w)%PRIME,-1,PRIME)%PRIME for w in nodes]
    result=[sum(w*v[j] for w,v in zip(l,nums))%PRIME for j in range(2)]
    assert result==zz
    return dict(direct=zz,recoil=result,node_activity=[sum(bool(v[j]) for v in nums) for j in range(2)])
def main():
    st=perf_counter();g,h,x1,x2,scales,slopes,lam=upper_rows()
    base=json.loads((ROOT/'A0019-upper-tensor.json').read_bytes());op=base['ordered_operator']
    f=base['fixture'];oa=base['orientation_axis']
    sites=json.loads((ROOT/'A0020-cayley.json').read_bytes())['rows'];results=[]
    target=Q(base['original']);values=[]
    for (i,s,t,G),site in zip(slopes,sites):
        controls();z=waves(f,oa,s,t,h)
        exact=[evaluate(z,z[2](x),op) for x in (x1,x2)]
        val=replay(z,(x1,x2),op,site);assert list(map(mod,exact))==val['direct']
        results.append(val);values.append(exact[0]-exact[1])
    total=sum(v*w for v,w in zip(values,lam));assert total==target
    reduced=sum(mod(w)*(q['recoil'][0]-q['recoil'][1]) for w,q in zip(lam,results))%PRIME
    assert reduced==mod(total)
    print(json.dumps(dict(prime=PRIME,fixture=f,orientation_axis=oa,ordered_operator=op,
        rational_target=str(target),modular_reconstruction=reduced,targets=results,regular_products=2*31*12,
        seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
