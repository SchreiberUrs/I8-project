"""Full matrix telescoping in independently chosen common and per-subset Fourier frames."""
from functools import cache
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from time import perf_counter
import json
from B10_neutral_fixture import W,fixture,boson,ch,ff,rawN,pmat
from B10_canonical_physical import tensor_frame,equal,safe
from B10_canonical_fp import U,V,add,mul
def main():
    t=perf_counter();hs,F=fixture();mat=[pmat(f) for f in F]
    dual=(3,-2,5,1);ell=[sum(a*b for a,b in zip(dual,h)) for h in hs];a=4
    hh=[add(h,mul(e,U)) for h,e in zip(hs,ell)]
    uv=add(V,mul(a,U));unit=[tuple(int(i==j) for j in range(11)) for i in range(11)]
    basis=[[boson(f,x) for x in unit[:5]+[U]] for f in F];quad={(i,j):ff(F[i],F[j]) for i,j in combinations(range(8),2)}
    def B(i,k):
        return sum((t*z for t,z in zip(k[:5]+(k[9],),basis[i]) if t),0*basis[i][0])
    @cache
    def group(S):
        h=add((0,)*11,*(hs[i] for i in S));BB,SS,_,_=tensor_frame(add(V,h))
        assert not any(SS.data%4);SS.data//=4
        return BB,SS
    counts=[0]*5
    for r in range(1,5):
        for S in combinations(range(8),r):
            I,T=group(S);K=add(uv,*(hh[i] for i in S));canon=add(V,mul(a+sum(ell[i] for i in S),U))
            G=rawN(K);Gnew=rawN(canon)
            for i in S:
                R=tuple(j for j in S if j!=i);B0,S0=group(R);B1,S1=group((i,))
                equal(safe(B1,B0),I);counts[0]+=1
                equal(safe(S1,S0),T);counts[1]+=1
                shift=B(i,hh[i]);old=B(i,add(uv,*(hh[j] for j in R)))+ch(shift)
                new=B(i,canon)-shift+ch(shift)
                equal(safe(I,old),safe(new,safe(B1,B0)));counts[2]+=1
                equal(safe(T,safe(G,mat[i])),safe(safe(Gnew,mat[i]),safe(S1,S0)));counts[3]+=1
            for i,j in combinations(S,2):
                R=tuple(k for k in S if k not in (i,j))
                Z=quad[i,j];J=group((i,j))[0];N=group(R)[0]
                equal(safe(I,Z),safe(Z,safe(J,N)));counts[4]+=1
    dst=W/'B10-moving-recheck.json';src=(Path(__file__),W/'B10-moving-frame.json',W/'B10-canonical-physical.json',W/'B10-fifth-probe.json')
    dst.write_text(json.dumps(dict(all_hard_subsets_through_degree_four=162,physical_intertwiners=counts,
       k_squared_over_two=a,ell_coordinates=dual,inputs={s.name:sha256(s.read_bytes()).hexdigest() for s in src}),indent=2)+'\n',encoding='utf-8')
    print(counts,round(perf_counter()-t,2),sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()

