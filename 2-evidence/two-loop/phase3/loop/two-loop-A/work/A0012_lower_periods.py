"""Route-U periods at three lower ordinary valences, for both primary loop families.
The two bare paths and endpoint tensors are unchanged as the long path is shortened.
"""
from A0012_multiray_period import Random,perf_counter,shifts
import A0012_multiray_cs as cs
import A0012_multiray_fp as fp
import json,sys
def main(n,rank):
    assert n%2==0 and 1<rank<n and rank<=6
    rng=Random(8791+31*n+rank)
    while True:
        p=[tuple(int(i==j) for j in range(rank)) for i in range(rank)]
        p.extend(tuple(rng.randrange(-3,4) for j in range(rank)) for i in range(n-1-rank))
        p.append(tuple(-sum(v[j] for v in p) for j in range(rank)))
        if all(any(q) for q in p):
            try:shifts(p);break
            except AssertionError:pass
    out={}
    for name,mod in [('physical',cs),('FP',fp)]:
        mod.inputs=lambda k:p
        t=perf_counter();value=mod.run(rank);out[name]={'seconds':perf_counter()-t,'period':value}
    print(json.dumps({'valence':n,'rank':rank,'families':out},indent=2))
if __name__=='__main__':main(*map(int,sys.argv[1:]))
