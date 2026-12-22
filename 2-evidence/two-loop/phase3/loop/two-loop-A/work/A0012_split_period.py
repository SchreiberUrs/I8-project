"""Exact projective integrals of the short and long Gaussian traces of a physical split."""
from A0012_quartic_period import *
from collections import defaultdict
def main(id):
    meta=json.loads((TRACK/f'work/A0012-split-poly-{id}.json').read_bytes())
    data=gzip.decompress((TRACK/f'work/A0012-split-poly-{id}.json.gz').read_bytes())
    assert hashlib.sha256(data).hexdigest()==meta['coefficient_sha256']
    z={tuple(k):tuple(map(int,v)) for k,v in json.loads(data)}
    hs=inputs(*meta['cnf'])[0];prefix=[(0,)*5]
    for i in meta['path']:prefix.append(add(prefix[-1],hs[i][:5]))
    assert len(prefix)==10 and prefix[-1]==scale(-1,hs[meta['label']][:5])
    st=perf_counter();means=mean_dictionary(prefix);T=defaultdict(lambda:[Q(0),Q(0)])
    for p,co in z.items():
        for j,c in enumerate(co):T[sum(p)][j]+=c*means.get(p,0)
    scalar=defaultdict(lambda:[Q(0),Q(0)])
    for m,pair in T.items():
        # On this word E3(q) is cubic, E1(q) is linear; no exceptional 1/(a+b) piece.
        if not m:
            assert not any(pair);continue
        for l in range(m):
            for j,c in enumerate(pair):
                if not c:continue
                D=11+2*(m+j);ex=(l,m-1-l+2*j,m)
                A,B,C=tuple(a+b for a,b in zip((2,1,10),ex))
                factor=prod(rising(a,b) for a,b in zip((2,1,10),ex))
                scalar[D,A,B,C][j]+=c*Q((-1)**m*comb(m-1,l)*factor,2*(1+j))
    by=[Q(0),Q(0)];records=[];used=0
    for (D,A,B,C),co in sorted(scalar.items()):
        if not any(co):continue
        v=mark_scalar(D,(A,B,C),0);assert v==beta_mark(D,A,B,C)
        for j,c in enumerate(co):by[j]+=v*c
        used+=bool(v);records.append([D,A,B,C,list(map(str,co)),str(v)])
    return dict(projective_Q=str(sum(by)),pieces_short_long=list(map(str,by)),ordered_scalar_kernels=len(records),
        nonzero_scalar_functions=used,degree_means={m:list(map(str,x)) for m,x in sorted(T.items())},rows=records,
        seconds=perf_counter()-st,convention='stripped ordered physical split contraction in the same pi/epsilon route-U units; excludes -1/12, real action couplings, wave normalizations and other terms.')
if __name__=='__main__':print(json.dumps(main(int(sys.argv[1]) if len(sys.argv)>1 else 0),indent=2))

