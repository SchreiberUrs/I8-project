"""Check mixed hard inputs directly with the reference stress and Chern-Simons tensors."""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations
from random import Random
from time import process_time
import json
from higher_upper_paths import (COST,ULTRA,read,check_stop,geometry,upper_pull,RHO,scale,wedge,dw,stress,cs,
    trace_reverse,maxwell_density,interior)

def main():
    t=process_time();tab=read(COST/'hard-pair-image-ranks.json')['branches']
    hh=read(ULTRA/'rank-three-angular-rule.json')['hard_pairs'];rng=Random(26517);counts=Counter()
    for ic in (0,3,6,11):
        for j in range(2):
            for leg in range(2):
                check_stop();cen,k,ignore,ns,mom=geometry(ic,j,0,leg)
                A=[upper_pull({int(m):Q(x) for m,x in p[leg].items()},scale(-1,RHO[j])) for p in hh[j]]
                F=[wedge(k,u) for u in A];zdata=tab[f'{ic},{j},{leg}']
                first={}
                def initial(i):
                    if i not in first:first[i]=([trace_reverse(stress(v,ns[i])) for v in F],[cs(v,ns[i]) for v in F])
                    return first[i]
                def check(w,s,vs):
                    line=zdata[','.join(map(str,w))][s]
                    if line==[2]:return
                    counts['zero or rank-one reference paths checked']+=1
                    if not line:assert not any(vs);return
                    aa,bb=line;keys=vs[0].keys()|vs[1].keys()
                    assert all(bb*vs[0].get(m,0)==aa*vs[1].get(m,0) for m in keys)
                    if not keys:return
                    # Independent signed endpoint contraction. The opposite pair can be any two fields.
                    weight={m:rng.randint(-101,101) for m in keys}
                    a,b=[sum(weight[m]*v for m,v in x.items()) for x in vs]
                    x,y=rng.randint(-31,31),rng.randint(-31,31)
                    val=(a/Q(aa) if aa else b/Q(bb))*(aa*x+bb*y)
                    assert a*x+b*y==val;counts['nonzero tensor with mixed test']+=1
                    counts['both hard columns active']+=bool(aa and bb)
                for i in range(12):
                    for s,vs in enumerate(initial(i)):check((i,),s,vs)
                for a,b in ((0,1),(2,2),(0,8),(1,3),(6,11),(5,7)):
                    w=(a,b)
                    for i,k2 in set(permutations(w)):
                        h,c=initial(i);n=ns[k2]
                        for z in (-3,Q(2,5)):
                            flux=[dw(mom((i,),z),v) for v in c]
                            check(w,0,[trace_reverse(stress(v,n)) for v in flux])
                            check(w,1,[cs(v,n) for v in flux])
                            check(w,1,[interior(mom(w,z),maxwell_density(v,n)) for v in h])
    check_stop();result=dict(counts=counts,cpu_s=process_time()-t)
    (COST/'hard-pair-projection-controls.json').write_text(json.dumps(result,indent=2)+'\n',encoding='ascii')
    print(result)
if __name__=='__main__':main()
