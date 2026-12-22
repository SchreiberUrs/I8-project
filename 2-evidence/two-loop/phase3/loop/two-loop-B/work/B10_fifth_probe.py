"""Exact test for true degree-five propagation on several actual neutral polarizations and physical rays."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from time import perf_counter
from zipfile import ZipFile
import json
from B10_neutral_fixture import W,PACK,SEP,D2,neutral,strength,run
from B10_ray_parametrix import K

def fixture(hard,a):
    fs=[]
    for h,v in zip(hard,a):
        c={}
        for j,t in enumerate(v):
            for w,n in neutral(h,j).items():c[w]=c.get(w,0)+t*n
        F=strength(tuple(h)+(0,)*6,c)
        fs.append({sum(1<<j for j in k):v for k,v in F.items()})
    return fs
def main():
    with ZipFile(PACK) as z:hard=json.loads(z.read('d9-ordinary-cut-coverage.json'))['geometries'][0]['center'][:8]
    with ZipFile(SEP) as z:fx=json.loads(z.read('compact-fixed-reference-tests.json'))['fixtures']
    with ZipFile(D2) as z:weights=list(map(int,json.loads(z.read('d2-source-only-dual.json'))['raw_integer_covector']))
    hs=[tuple(h)+(0,)*6 for h in hard];indices=[i for i,v in enumerate(weights) if v]
    dirs=[K,(-4,2,1,6,4,2,4,8,-2,3,2),(3,4,2,-5,2,1,1,2,-2,5,0)]
    t=perf_counter();data=[]
    for ix,q in [(0,1),(3,0),(17,2),(51,0),(97,1),(173,2),(220,1)]:
        row=indices[ix];f=fixture(hard,fx[row][2][:8])
        res={}
        for sp in ('boson','RS'):
            v=run(sp,hs,f,dirs[q],(Q(1,8),Q(1,3)))
            res[sp]=dict(counts=v['nonzero_subset_sources'],sample=v['first_nonzero_by_degree'].get(5),
                 all_vectors_sha256=v['all_nonzero_vectors_sha256'])
        data.append(dict(row=row,ray=dirs[q],results=res))
        print(row,[v['counts'][5] for v in res.values()],round(perf_counter()-t,1),flush=True)
    dst=W/'B10-fifth-probe.json';src=(Path(__file__),W/'B10-neutral-inverse.json',W/'B10_neutral_fixture.py',PACK,SEP,D2)
    dst.write_text(json.dumps(dict(tests=data,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print(sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()

