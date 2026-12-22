"""Check the split-to-unit transport against the independent compact 3321 duals."""
from B6_split_to_unit import convert,check_star
from B6_unit_3321 import unit
from B6_compact_3321 import seeds,swap,plus,gram,act,bottom,project_low,null
from B5_soft_3321_reads import ks
from B5_soft_mixed_exact import Exact,np
from flint import fmpq_mat
from pathlib import Path
import json
def main():
    check_star();W=Path(__file__).parent
    w=np.array(json.loads((W/'B5-soft-3321-reads.json').read_bytes())['dual_top_annihilators'],np.int64).T
    t=Exact(ks,7,True);n,X=t.start();J={d:x.copy() for d,x in X.items()}
    for d,x in X.items():
        e=(d[1],d[0],d[2],d[3]);src,_=t.indices(d,(0,0,0));_,ix=t.indices(e,(0,0,0))
        J[e][[ix[b,a,c,h] for a,b,c,h in src]]+=(-1)**(d[0]*d[1])*x
    terms=[]
    for d,y in J.items():
        ids,_=t.indices(d,(0,0,0))
        for j,ab in zip(ids,y@w):
            if np.any(ab):terms.append((d,j.tolist(),ab.tolist()))
    ds=convert(ks,terms);sc=seeds();base=[plus(sc[i],swap(sc[i])) for i in (0,1,3,4,5,6)]
    u=[unit(x) for x in base];G=gram(u)
    big=gram(u+ds);P=fmpq_mat([[big[i,6+j] for j in range(2)] for i in range(6)])
    coeff=G.inv()*P
    for j,d in enumerate(ds):
        keys=set(d).union(*[x.keys() for x in u])
        assert all(sum(coeff[i,j]*u[i].get(k,0) for i in range(6))==d.get(k,0) for k in keys)
    K=null(gram([project_low(act(x,0,True)) for x in base]))
    pairing=coeff.transpose()*G*K
    assert pairing.rank()==2
    for j in range(2):
        v={k:sum(coeff[i,j]*base[i].get(k,0) for i in range(6)) for k in set().union(*[x.keys() for x in base])}
        from math import lcm
        den=lcm(*(int(q.q) for q in v.values()))
        v={k:int(q*den) for k,q in v.items() if q}
        for o in range(8):v=act(v,o,False)
        assert not np.any(bottom(v))
    print('Transport coefficients',coeff,'independent evaluated pairings',pairing,flush=True)
if __name__=='__main__':main()
