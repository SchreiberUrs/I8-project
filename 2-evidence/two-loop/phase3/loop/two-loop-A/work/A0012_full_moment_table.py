"""Replay every ordered covariance key and every required two-normal type
without retaining an 801735-entry Python cache. Hash canonical rational values."""
from A0012_ordinary_moments import Q,cov,triples
from pathlib import Path
from hashlib import sha256
from time import perf_counter
import json
def main():
    start=perf_counter();root=Path(__file__).resolve().parents[1];allhash=sha256();by={};total=0
    for r in range(1,23):
        h=sha256();n=0;t=perf_counter()
        for a,b,c in triples(11+r):
            if any((z/s).exists() for z in (root,root.parent) for s in ('STOP','PAUSE')):raise SystemExit('control file')
            for u in range(r+1):
                for v in range(r-u+1):
                    w=r-u-v;x=cov(a,b,c,u,w,v)
                    h.update(f'{a},{b},{c},{u},{w},{v}:{x}\n'.encode());n+=1
            cov.cache_clear()
        by[r]=[n,h.hexdigest(),perf_counter()-t];allhash.update(h.digest());total+=n
    harmonics={}
    for r in range(1,13):
        for b in range(r//2+1):
            a=r-b
            x=sum((Q(1,1+j) for j in range(a)),Q(0))+sum((Q(2,1+2*j) for j in range(b)),Q(0))
            harmonics[a,b]=str(x)
    assert total==801735 and len(harmonics)==48
    print(json.dumps(dict(count=total,ordered_digest=allhash.hexdigest(),by_rank=by,
       harmonic_multipliers={f'{a},{b}':x for (a,b),x in harmonics.items()},
       seconds=perf_counter()-start),indent=2))
if __name__=='__main__':main()
