"""Validate the entire neutral library on the 24 independent physical polarizations of the fixed eight-wave problem."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations,product
from pathlib import Path
from time import perf_counter
from zipfile import ZipFile
import json
from B9_weighted_contact import W,G,form,PACK,SEP,D2
from B10_neutral_library import load_library,coefficients,combination,directions,boson,rawN,pmat,slash,fm,ff
from B10_canonical_physical import equal
def main():
    tick=perf_counter();dp,ops=load_library()
    with ZipFile(PACK) as z:H=json.loads(z.read('d9-ordinary-cut-coverage.json'))['geometries'][0]['center'][:8]
    with ZipFile(SEP) as z:fx=json.loads(z.read('compact-fixed-reference-tests.json'))['fixtures']
    with ZipFile(D2) as z:weights=list(map(int,json.loads(z.read('d2-source-only-dual.json'))['raw_integer_covector']))
    basis=[{int(k):v for k,v in q.items()} for q in dp['basis']]
    def flux(h,a):
        p={i:v for i,v in enumerate(h) if v}
        return G['formwed_vec'](p,form(h,tuple(a)+(0,)))
    def test(F,v):
        y={k:sum(w*f.get(k,0) for w,f in zip(v,basis)) for k in set().union(*basis)}
        assert F=={k:a for k,a in y.items() if a}
    coord={};fields={};matchecks=[0]*4;wlist=directions()
    for i,h in enumerate(H):
        k=next(j for j,z in enumerate(h) if z);assert h[k]==1
        for a in (v for v in range(4) if v!=k):
            F=flux(h,[int(j==a) for j in range(4)]);f=coefficients(dp,F);test(F,f)
            fields[i,a]=F;coord[i,a]=f
            for j,w in enumerate(wlist):
                mm=(boson(F,w),rawN(w)@pmat(F),slash(w)@fm(F))
                for g,B in enumerate(mm):
                    x,d=combination(ops,g,j,f);equal(x,d*B);matchecks[g]+=1
    for a,b in combinations(fields,2):
        if a[0]==b[0]:continue
        T=ff(fields[a],fields[b]);x,d=combination(ops,3,255,coord[a],coord[b]);equal(x,d*T);matchecks[3]+=1
    charged=0;actual=0
    for ix,w in enumerate(weights):
        if not w:continue
        for i,(h,a) in enumerate(zip(H,fx[ix][2][:8])):
            k=next(j for j,z in enumerate(h) if z)
            e=[j for j in range(4) if j!=k];p=[a[j]-h[j]*a[k] for j in e]
            c=[sum(n*coord[i,t][j] for n,t in zip(p,e)) for j in range(20)]
            test(flux(h,a),c);actual+=1
    dst=W/'B10-library-recheck.json';src=(Path(__file__),W/'B10-neutral-library.json',W/'B10_neutral_library.py',PACK,SEP,D2,
           W.parents[3]/'I8/2-evidence/two-loop/gateA/A2-clifford-lab.py')
    dst.write_text(json.dumps(dict(all_physical_polarization_generators=len(fields),full_fibre_matrix_comparisons=matchecks,
      all_actual_signed_neutral_coordinates_checked=actual,linear_span_dimension=20,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print(matchecks,actual,round(perf_counter()-tick,1),sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()

