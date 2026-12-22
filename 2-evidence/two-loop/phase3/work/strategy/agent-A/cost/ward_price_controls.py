"""Independent Boolean membership, real spinor fixture and exact packing spot checks."""
from collections import Counter
from functools import cache
from itertools import combinations,permutations
from math import comb,prod
from random import Random
from time import perf_counter,process_time
import json
from restricted_ward_profiles import (np,WEIGHTS,PRIMES,physical_blocks,BothMenus,
    build,spectator_table,pack_table,capacity_table,central_bounds,prepare,read,COST,check_stop)
from flint import nmod_mat,fmpz_mat

def spinor_fixture():
    g=[(-1)**i*comb(8,i) for i in range(9)]
    assert all(sum(a*i**k for i,a in enumerate(g))==0 for k in range(8))
    rows=[[i**k for i in range(9)] for k in range(7)]
    tested=0;nonzero=0
    for d in range(2,8):
        state={sum(1<<j for j in ix):int(fmpz_mat([[r[j] for j in ix] for r in rows[:d]]).det())
               for ix in combinations(range(9),d)}
        assert all(state.values())
        for row in rows[:2]:
            for create in (False,True):
                s=Counter()
                for m,c in state.items():
                    for j,b in enumerate(row):
                        if bool(m>>j&1)==create:continue
                        sign=(-1)**((m&((1<<j)-1)).bit_count())
                        s[m^(1<<j)]+=sign*c*b*(1 if create else g[j])
                assert s and not any(s.values())
                tested+=len(s);nonzero+=sum(a!=0 for a in state.values())
    return dict(spinor_rows=rows[:2],signed_norms=g,component_equations=tested,nonzero_input_terms=nonzero)

def pack_controls(support,proof):
    perms=[tuple(WEIGHTS.index(tuple(w[j]*s for j,s in zip(p,sg))) for w in WEIGHTS)
           for p in permutations(range(3)) for sg in WEIGHTS]
    def rotate(m,p):return sum(1<<p[i] for i in range(8) if m>>i&1)
    @cache
    def orbit(m):return tuple(sorted({rotate(m,p) for p in perms}))
    def fit(masks,occupied=0):
        if not masks:return []
        for m in orbit(masks[0]):
            if occupied&m:continue
            tail=fit(masks[1:],occupied|m)
            if tail is not None:return [m]+tail
        return None
    rand=Random(20261121);done=0;worst=8
    for k,(lo,two) in proof.items():
        if not two:continue
        a,b=two
        sam=lambda p:[rand.choice([m for m in sorted(support) if m.bit_count()<=r]) for r in p]
        A=fit(sam(a));B=fit(sam(b));assert A is not None and B is not None
        ua=sum(A);ub=sum(B)
        common=min(perms,key=lambda p:(ua&rotate(ub,p)).bit_count())
        B=[rotate(m,common) for m in B]
        M=[];mc=0
        for i,m in enumerate(A+B):
            for f in range(8):
                if m>>f&1:
                    x=[0]*16;x[f]=1;x[f+8]=i+1;M.append(x);mc+=1
        central=[[int(i==j) for j in range(8)]+[0]*8 for i in range(8)]
        rc=nmod_mat(M+central,65521).rank()
        rm=nmod_mat(M,65521).rank() if M else 0
        assert rm==mc and rc-rm>=lo
        worst=min(worst,rc-rm-lo);done+=1
    return dict(exact_matrix_checks=done,minimum_slack=worst)

def boolean_control(m,values,tariffs):
    types=sorted(m.types);system,cl,meta=build(m,True,True);n,ar,ir,heads,owner,ic,_=system
    dims,det,sup=spectator_table(types);_,good,_=pack_table(sup);pack,proof=capacity_table(good)
    ce,_=central_bounds(types,65521);km,union=prepare(types,ce,meta,system,cl)
    pp=np.asarray(PRIMES,dtype=np.int64);unA,unB,unC,uks,uslots=union
    def permits(dead,cls,needed):
        # Explicit dead-component sets; comparison uses only bought/not-bought.
        bad=dead[:,:,0].astype(np.uint8)+2*dead[:,:,1]
        rk=dims[cls,bad];key=np.minimum(65536,pp[rk].prod(axis=1))
        return (rk.sum(axis=1)<=16)&(pack[key]>=needed)
    checks=[]
    for r,cap in [(3,463470699.2149799),(3,587706304.6392696),(4,661052526.0610592),(5,1846659041.8596923),(6,3787902578.0989814)]:
        mask=np.append(values[:,r-3]<=cap,True);initial=int(mask[:-1].sum());rounds=[]
        for t in range(90):
            check_stop();absent=~mask
            valid=permits(absent[n],cl,km);irs=np.zeros(ic,bool)
            np.logical_or.at(irs,ir,valid[ar]);slots=np.logical_and.reduceat(irs,heads)
            uni=permits(absent[unA]|absent[unB],unC,uks)
            np.logical_or.at(slots,uslots,uni)
            nxt=mask.copy();np.logical_or.at(nxt,owner,slots)
            steps=int(np.count_nonzero(nxt!=mask));rounds.append(steps)
            if not steps:break
            mask=nxt
        expected=tariffs[:,r-3]<=cap
        assert np.array_equal(mask[:-1],expected),(r,cap,int(np.count_nonzero(mask[:-1]!=expected)))
        checks.append(dict(rank=r,cap=cap,initial=initial,final=int(expected.sum()),rounds=rounds))
    return checks,pack_controls(sup,proof)

def main():
    st=perf_counter();cpu=process_time();m=BothMenus()
    a,known=m.history();v=np.array(m.conservative(a,known));tar=np.asarray(read(COST/'restricted-ward-profiles.json')['effective_prices'])
    f=spinor_fixture();ch,pa=boolean_control(m,v,tar)
    print('fixture',f['component_equations'],'packing',pa,'seed closures',[(x['rank'],x['initial'],x['final']) for x in ch],flush=True)
    check_stop();(COST/'ward-price-controls.json').write_text(json.dumps(dict(fixture=f,packing=pa,closures=ch,
        cpu_s=process_time()-cpu,elapsed_s=perf_counter()-st),indent=2)+'\n','ascii')
if __name__=='__main__':main()
