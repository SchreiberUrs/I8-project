"""Weight-pruned physical classical currents with eight null three-form backgrounds."""
from functools import cache
from math import comb
from collections import Counter
from itertools import product
from A0012_tree_transport import root,coefficient_jets
import json
from time import perf_counter
LIMIT={'H':4,'C':6,'S':7}
FROZEN=(('C',(-6,)),)
@cache
def prof(n,A,S):
    ans={};cnt=Counter()
    if n<0:return ans,cnt
    if not (A or S):return ({'C':{-6}} if n==1 else {}),cnt
    if n==0 and A+S==1:
        return ({'C':{6,2,-2,-6}} if A else {'S':{-3,-7}}),cnt
    def add(terms,extra,k):
        for tags in product(*(z.items() for z in terms)):
            ids=tuple(s for s,w in tags)+('C',)*extra
            for o in LIMIT:
                fam=root(ids+(o,))
                if not fam:continue
                # At most one spin line. Two derivatives at a bosonic vertex;
                # one derivative plus the adjacent slash for a spin output.
                wts={sum(x)-6*extra+d for x in product(*(w for s,w in tags)) for d in (4,0,-4)}
                keep={w for w in wts if -LIMIT[o]<=w<=LIMIT[o]}
                if keep:
                    ans.setdefault(o,set()).update(keep)
                    cnt[fam]+=k
    for e in range(1,n+1):
        sub=prof(n-e,A,S)[0];add([sub],e,comb(n,e))
    if A and S:
        for e in range(n+1):
            for a in range(n-e+1):
                b=n-e-a
                add([prof(a,1,0)[0],prof(b,0,1)[0]],e,comb(n,e)*comb(n-e,a))
    return ans,cnt
def main():
    states=Counter();updates=Counter();specs={}
    for A,S in ((1,0),(0,1),(1,1)):
        col={}
        for n in range(9):
            args,update=prof(n,A,S)
            col[n]={k:sorted(v) for k,v in args.items()}
            if n+A+S>8:continue
            for s in args:states[s]+=comb(8,n)
            for s,v in update.items():updates[s]+=comb(8,n)*v
        specs[str((A,S))]=col
    states['C']+=8
    def local(m,A,S):
        out=Counter()
        for n in range(m+1):
            if n+A+S<=8:
                for tag in prof(n,A,S)[0]:
                    out[m-n+2]+=comb(m,n)
        if A and S:
            for a in range(m+1):
                for b in range(m-a+1):
                    if max(a,b)>7:continue
                    out[m-a-b+3]+=comb(m,a)*comb(m-a,b)*len(prof(a,1,0)[0])*len(prof(b,0,1)[0])
        return dict(sorted(out.items()))
    print(json.dumps(dict(weights=specs,proper_currents=dict(states),species_rooted_updates=dict(updates),
      local_ordinary_ghost_raw_slots=local(8,1,1),compensate_neutral=local(7,1,1),compensate_charged_boson=local(8,0,1),compensate_spinor=local(8,1,0)),indent=2))
if __name__=='__main__':main()

