"""Finite ordinary Route-U vacuum library for every external physical sector
through ten slots, and one-worker timings for general matched moment entries."""
from A0012_schwinger import radial,rising,Q,comb,cache
from pathlib import Path
from itertools import product
from math import factorial
from time import perf_counter
from hashlib import sha256
import json
def triples(s):
    for a in range(1,s-1):
        for b in range(1,s-a):yield a,b,s-a-b
@cache
def cov(a,b,c,u,w,v):
    # k,l,k-l, exactly one fixed tangent/normal pairing pattern;
    # expand its covariance monomial before applying polarizer contractions.
    r=u+w+v;D=11+2*r;assert a+b+c==11+r
    return sum((Q(comb(u,i)*comb(v,j)*rising(a,j)*rising(b,i)*rising(c,r-i-j),2**r)*radial(D,a+j,b+i,c+r-i-j)
       for i in range(u+1) for j in range(v+1)),Q(0))
def go():
    t=perf_counter();R=Path(__file__).parent;z=json.loads((R/'A0012-ordinary-species.json').read_bytes())['census']
    env={};allr=set()
    for key,rows in z.items():
        h,c,s=map(int,key.split(','));d=20-s//2
        for e,ph,fp in rows:
            rmax=e+d-11
            if rmax<1:continue
            env[e,s]=dict(derivative_degree=d,vacuum_pairs=[max(1,e-11),rmax],max_normal_pairs=min(e-1-(s+3)//4,rmax))
            allr.update(range(max(1,e-11),rmax+1))
    tables=[];hashes=sha256();pieces=0;by={};entries=0
    for r in sorted(allr):
        D=11+2*r;n=0
        for a,b,c in triples(D):
            if a>b or b>c:continue
            v=radial(D,a,b,c);assert v
            hashes.update(f'{D}:{a},{b},{c}={v}\n'.encode());n+=1
        base=comb(10+r,2)*comb(r+2,2);by[r]=[D,n,base];entries+=base
    tm=perf_counter()-t;probes=[]
    for r in (1,3,6,10,14,18,22):
        before=perf_counter();n=0;h=sha256();D=11+r;a=D//3;b=(D-a)//2;c=D-a-b
        for u in range(r+1):
            for v in range(r-u+1):
                w=r-u-v;val=cov(a,b,c,u,w,v)
                h.update(f'{val}\n'.encode());n+=1
        probes.append([r,n,perf_counter()-before,h.hexdigest()])
    return dict(unordered_scalar_keys=sum(q[1] for q in by.values()),scalar_secs=tm,scalar_sha256=hashes.hexdigest(),
      ordered_covariance_master_keys=entries,by_pairs=by,sector_envelope={f'{e},{s}':v for (e,s),v in sorted(env.items())},
      timing_by_pairs=probes,normal_harmonics=sum(h//2+1 for h in range(1,13)),max_vacuum_pairs=max(allr),
      scope='generic universal vacuum Taylor table, intentionally includes unused keys at specific routings; all numerator moments of both ordinary families use this same library')
if __name__=='__main__':print(json.dumps(go(),indent=2))

