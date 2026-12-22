"""Full bare three-form propagator between two CJS commuting SUSY ghost
vertices. Check its action on Clifford grades by 32-square tensor sewing.
"""
from A0012_unmarked_sunset import free,M3,exterior,vec,unit,add,scale,inner,csr_matrix,np,G
from A0012_actual_fp import fm
from A0012_boson_response import divergence
from A0013_angular_transfer import controls
from math import comb
from itertools import combinations
from functools import cache
from time import perf_counter
from hashlib import sha256
import json
@cache
def blade(m):
    a=[];b=[];v=[]
    for j in range(32):
        for i,w in G['blade_basis'](m,j).items():a.append(i);b.append(j);v.append(int(w))
    return csr_matrix((v,(a,b)),shape=(32,32),dtype=np.int64)
def choose(n,k):return comb(n,k) if 0<=k<=n else 0
def kraw(g,n):return sum((-1)**i*choose(g,i)*choose(n-g,3-i) for i in range(4))
def gamma(f):
    return sum((int(x)*blade(m) for m,x in f.items()),csr_matrix((32,32),dtype=np.int64))
def main():
    controls();t=perf_counter();C=free()[0].tocsc();checks=0;h=sha256()
    for r in (unit(11,10),add(unit(11,0),unit(11,6)),add(unit(11,0),scale(3,unit(11,5)),unit(11,10))):
        F=[fm(exterior(vec(r),{m:1})) for m in M3];pairs=[]
        for i,V in enumerate(F):
            j=int(C.indices[C.indptr[i]]);c=int(C.data[C.indptr[i]])
            if V.nnz and F[j].nnz:pairs.append((V,c*F[j]))
        for g in range(6):
            indices=list(combinations(range(11),g));J=[indices[i] for i in sorted({0,len(indices)//3,len(indices)//2,len(indices)-1})]
            for ids in J:
                m=sum(1<<i for i in ids);X=blade(m)
                result=sum((v@X@w for v,w in pairs),csr_matrix((32,32),dtype=np.int64))
                simple=kraw(g,10)*inner(r,r)*X
                if g:
                    H=exterior(vec(r),divergence(r,{m:1}))
                    simple-=2*kraw(g-1,9)*gamma(H)
                Z=result-simple;Z.eliminate_zeros();assert not Z.nnz,(r,g,ids)
                h.update(result.toarray().astype('<i8').tobytes());checks+=1
    return dict(checks=checks,trace_sha256=h.hexdigest(),stripped_after_pinching={g:(-2*kraw(g-1,9) if g else 0) for g in range(6)},
        signed_grade_one_with_trace=32*(-2*kraw(0,9)),seconds=perf_counter()-t)
if __name__=='__main__':print(json.dumps(main(),indent=2))
