"""One full 1,848-product screened upper B10 contraction for a named ordinary
physical graph word. The denominator data are identical across all products.
"""
from A0012_actual_cs_period import *
import A0012_actual_cs as base
from flint import fmpz_mpoly_ctx
from hashlib import sha256
def run(ix=0):
    rec=json.loads((TRACK/'work/A0012-actual-cs.json').read_bytes())['examples'][ix]
    path=tuple(rec[3]);fs,w=vp.load_public();vp.load_public=lambda:(fs,w)
    dets=json.loads((TRACK/'work/A0012-charged-volume.json').read_bytes())['0'];C=defaultdict(Q)
    start=perf_counter();tested=nonzero=0;states=g=d=None;z1=Q(0);ring=None
    for j,weight in enumerate(w):
        if not weight:continue
        for o in (0,1):
            for a in range(4):
                if any((b/n).exists() for b in (TRACK,TRACK.parent) for n in ('STOP','PAUSE')):raise SystemExit('control file')
                p,fac,ring=tracepoly(j,o,a,path);tested+=1;nonzero+=bool(p)
                c=Q(int(weight)*(-1)**o,8)/Q(dets[4*o+a][0])*fac
                for u,v in p.terms():C[tuple(map(int,u))]+=int(v)*c
                z1+=c*evaluate(j,o,a,path,(2,-1,3,5,2),True)
        base.vertices.cache_clear()
    C={k:v for k,v in C.items() if v};den=lcm(*(v.denominator for v in C.values()))
    pol=ring.from_dict({k:int(v*den) for k,v in C.items()});q=(2,-1,3,5,2)
    arg=tuple(q[i]-q[4]*R[i] for i in range(4))+(q[4],);assert int(pol(*arg))==z1*den
    states,g,d=geometry(path,ring);secs=perf_counter()-start;ans,counts=integrated(pol,Q(1,den),states,g,d)
    payload=[[list(k),str(v)] for k,v in sorted(C.items())];raw=json.dumps(payload,separators=(',',':')).encode('ascii')
    (TRACK/f'work/A0012-signed-cs-poly-{ix}.json.gz').write_bytes(gzip.compress(raw,mtime=0))
    return dict(word=path,raw_products=tested,nonzero_component_polynomials=nonzero,summed_polynomial_terms=len(C),
       numerator_sha256=sha256(raw).hexdigest(),direct_integer_sample_after_weights=str(z1),normal_residue=str(ans),
       polynomial_and_direct_sew_seconds=secs,period_seconds=perf_counter()-start-secs,counts=counts,
       units='all signed neutral row and charged trace/lift factors included. Common Gate A2 normalization, RS numerator scale 81^2, field/graph/fermion coupling factors still factored out. Only the B10 part of one oriented graph word.')
if __name__=='__main__':print(json.dumps(run(int(sys.argv[1]) if len(sys.argv)>1 else 0),indent=2))

