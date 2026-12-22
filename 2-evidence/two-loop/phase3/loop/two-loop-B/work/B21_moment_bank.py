"""Export the signed triangle moment polynomials for native contractions, with exact Cartesian point controls."""
import argparse
from collections import Counter
from io import BytesIO
from itertools import product
from random import Random
from B21_common import WORK,record,timing,perf_counter,sha256
from B21_three_periods import CDEN,PKEYS,TINT,raw_maps,weights
from B21_mixed_inputs import integer,INT
from B21_kernels import save
from B21_hessian import subsets

OUT=WORK/'B21-moment-bank.bin.gz'


def main(verify):
    tic=perf_counter();buf=BytesIO();wi=lambda k:buf.write(INT.pack(k))
    integer(buf,4*CDEN);wi(len(PKEYS))
    for key in PKEYS:
        vals=TINT[key];wi(len(vals))
        for a,b,c,v in vals:
            for i in (a,b,c):wi(i)
            integer(buf,v)
    maps=[raw_maps(q) for q in ('K','Z')]
    canonical=sorted({(h,s) for mm in maps for seq in mm.values() for h,s,_ in seq})
    ids={v:i for i,v in enumerate(canonical)}
    wi(len(ids));quant=0
    for h,ls in canonical:
        co=Counter()
        for pt in product(range(3),repeat=len(ls)):
            if any(s==0 and not k for (_,s),k in zip(ls,pt)):continue
            factors=[]
            for (a,s),k in zip(ls,pt):
                # code a is p[a], 11+a is P[a].
                field=(s if not k else (2 if k==1 else 1))
                factors.append(a+(11 if field==1 else 0))
            co[PKEYS.index((h,pt.count(1),pt.count(2))),tuple(sorted(factors))]+=(-1)**(pt.count(1)+pt.count(2))
        co={z:v for z,v in co.items() if v};wi(len(co));quant+=len(co)
        for (k,fs),v in co.items():
            wi(k);wi(v);wi(len(fs))
            for b in fs:wi(b)
    for mm in maps:
        wi(len(mm))
        for key,pat in mm.items():
            wi(key);wi(len(pat))
            for h,s,v in pat:wi(ids[h,s]);wi(v)
    # Numerical here means exact integer moment evaluation at momenta, without loop quadrature.
    rng=Random(21992);probes=[]
    for it in range(2):
        p=tuple(rng.randrange(-5,6) if i in (0,1,3,5,6,8) else 0 for i in range(11))
        P=tuple(rng.randrange(-5,6) if i in (0,1,3,5,6,8) else 0 for i in range(11))
        for z in p+P:wi(z)
        for label in ('K','Z'):
            w,d=weights(p,P,label);assert d==4*CDEN
            for k in raw_maps(label):integer(buf,w[k])
        probes.append([p,P])
    raw=buf.getvalue();save(OUT,raw,verify)
    res=dict(raw_SHA256=sha256(raw).hexdigest(),mean_polynomials=len(ids),expanded_mean_terms=quant,raw_K_and_constant_moment_slots=list(map(len,maps)),reference_momenta=probes)
    print(record('moment-bank',res,verify),flush=True);timing('moment-bank',dict(wall_seconds=perf_counter()-tic),verify)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)
