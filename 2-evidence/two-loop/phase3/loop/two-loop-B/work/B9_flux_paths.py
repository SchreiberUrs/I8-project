"""Highest-weight pathways for the two extremal angular blocks before identical-field statistics."""
from collections import Counter
from functools import cache
from pathlib import Path
import hashlib
import json
from B9_angular_ranks import tensor5

W=Path(__file__).resolve().parent
ZERO=(0,)*5

@cache
def path(mu,remaining):
    if not remaining:
        return [ZERO] if mu==ZERO else []
    # Reciprocity with the self-dual exterior four of the real vector.
    allowed=[]
    for v,n in tensor5(mu,4).items():
        if all(sum(v[:j]) <= min(j,4)*(remaining-1) for j in range(1,6)):
            allowed.append((sum(v),v,n))
    for _,v,n in sorted(allowed):
        sub=path(v,remaining-1)
        if sub:
            return sub+[mu]
    return []

def metric_neighbours(mu):
    out=Counter()
    for one,n in tensor5(mu,1).items():
        for two,m in tensor5(one,1).items():
            out[two]+=n*m
    out.subtract(tensor5(mu,2))
    out[mu]-=1
    assert all(v>=0 for v in out.values())
    return +out

def main():
    raw=W/'B9-flux-blocks.json'
    tests=json.loads(raw.read_bytes())['content_bounds']
    out={}
    for key,h,c in [('0,10,0',0,10),('1,9,0',1,9)]:
        target=tuple(tests[key][2])
        ends=[target] if not h else sorted(metric_neighbours(target))
        found=[]
        for other in ends:
            if other[0]>c or sum(other)>4*c:
                continue
            found=path(other,c)
            if found:
                break
        assert found
        assert all(tensor5(a,4)[b]>0 for a,b in zip(found,found[1:]))
        if h:
            assert metric_neighbours(found[-1])[target]>0
            found.append(target)
        out[key]=found
    dest=W/'B9-flux-paths.json'
    dest.write_text(json.dumps(dict(paths=out,inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
        for p in (Path(__file__),raw,W/'B9_angular_ranks.py')}),separators=(',',':'))+'\n',encoding='utf-8')
    print(out,hashlib.sha256(dest.read_bytes()).hexdigest())

if __name__=='__main__':
    main()
