"""Complete compiled stationary-word census at tariff maxima, retaining all local current profiles."""
from collections import Counter
from time import perf_counter
import json
from A0022_flow import batch,word
from A0022_price import axes_key
from A0019_primitive_price import load
from B19_torus_price import archive
from B19_mergers import separate
from A0013_angular_transfer import controls
def main():
    st=perf_counter();controls();meta=[];cases=[];book=load('A0022-price-initial')
    for q in book['models']['angular']['ranks']:
        k=q['outer'];chart=q['chart'];v=q['weights'];n=len(v[0]);w=separate(k,chart)
        fixed=axes_key(w,v);ax=tuple(zip(*(t for g in fixed for t in g)))
        f,out,lab,keys=archive(chart,n);row=f[q['index']]
        assert keys[out[q['index']]]==k
        c=Counter()
        for j,count in enumerate(row):
            if count:
                counts=load('A0021-price-pooled')['units'][keys[j]]['orbits']
                for a,val in enumerate(counts):c[a]+=int(count)*val
        cases.extend([(k,ax,'ward',True,0),(k,ax,'dressed',True,0)])
        meta.append(dict(rank=q['rank'],chart=chart,outer=k,weights=v,classical_placements=int(row.sum()),species_blind_separate_orbits=[c[i] for i in range(3)]))
    data=batch(cases)
    for i,r in enumerate(meta):
        a,b=data[2*i:2*i+2];assert all(x<=y<=z for x,y,z in zip(a,b,r['species_blind_separate_orbits']))
        r.update(bare=a,compiled_full=b)
    print(json.dumps(dict(cases=meta,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

