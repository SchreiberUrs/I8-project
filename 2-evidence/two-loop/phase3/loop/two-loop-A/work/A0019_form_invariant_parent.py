"""Select a two-metric seven-field-strength ambient witness at weight 20.

The four derivatives on form slots 0..3 are in the volume, that on slot
4 meets the screened metric, and derivatives on 5,6 meet slots 2,3.
This assignment permits a direct field-strength completion on the fixture.
"""
from A0019_metric_parent import ROOT,evaluate,generate,controls,Random,np,json,perf_counter
import sys


def recipe(seed):
    pair_rng=Random(seed)
    pairs=[tuple(pair_rng.sample([i for i in range(7) if i!=j],2)) for j in (4,5,6)]
    return (4,(0,1,2,3),5,6,pairs)


def main():
    p=int(sys.argv[1]) if len(sys.argv)>1 else 1009
    first=int(sys.argv[2]) if len(sys.argv)>2 else 0
    count=int(sys.argv[3]) if len(sys.argv)>3 else 12
    t=perf_counter()
    cache=ROOT/f'A0019-metric-data-{p}.npz'
    if cache.exists():
        with np.load(cache) as f:z={k:f[k] for k in f.files}
    else:
        z=generate(p)
        np.savez_compressed(cache,**z)
    rows=[]
    for seed in range(first,first+count):
        controls()
        v,blocks=evaluate(z,recipe(seed),p)
        rows.append(dict(seed=seed,recipe=recipe(seed),potential_value=v,
            seven_field_strengths=12*v%p,by_merged_neutral=blocks))
        if v:break
    print(json.dumps(dict(prime=p,rows=rows,seconds=perf_counter()-t),indent=2))

if __name__=='__main__':main()
