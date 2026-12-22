"""Three-body Dalitz and Haar moments on actual rank-six sourced tensor shards."""
from fractions import Fraction as Q
from itertools import product,combinations
from math import prod
from collections import defaultdict
import json,gzip,hashlib,sys
from pathlib import Path
from ward_single_cut import simple_phase_residue

HERE=Path(__file__).resolve().parent
TRACK=HERE.parents[1]/'loop'/'two-loop-B'/'work'
zero=(0,0,0)
one={zero:Q(1)}
X=[{tuple(int(i==j) for i in range(3)):Q(1)} for j in range(3)]
def add(*parts):
    z=defaultdict(Q)
    for scale,f in parts:
        for key,x in f.items():z[key]+=scale*x
    return {k:v for k,v in z.items() if v}
def mul(*terms):
    out=one
    for u in terms:
        z=defaultdict(Q)
        for a,x in out.items():
            for b,y in u.items():z[tuple(i+j for i,j in zip(a,b))]+=x*y
        out=z
    return out

energy=[add((Q(1,2),one),(-Q(1,2),u)) for u in X]
def gram(i,j):
    g=mul(energy[i],energy[j])
    return g if i==j else add((1,g),(-Q(1,2),X[3-i-j]))
def mean(f):
    a=Q(9,2)
    return sum(v*prod(prod((a+i for i in range(j)),start=Q(1)) for j in k)
               /prod((3*a+i for i in range(sum(k))),start=Q(1)) for k,v in f.items())

def principal():
    res=simple_phase_residue(11);d=10
    u=-res*mean(mul(gram(0,0),energy[1]))/d
    v=-res*mean(mul(gram(0,1),energy[0]))/d
    tags=(0,0,1,2)
    pairings=(((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2)))
    forms=[mean(mul(*(gram(tags[i],tags[j]) for i,j in pair))) for pair in pairings]
    # Inverse of the Haar Gram matrix with diagonal d^2 and off-diagonal d.
    doubles=[res*(a-sum(forms)/(d+2))/(d*(d-1)) for a in forms]
    singles={}
    for k,pair in enumerate(pairings):
        for ij,cd in (pair,pair[::-1]):
            i,j=ij;c,e=cd
            rc=-res*mean(mul(gram(tags[i],tags[j]),energy[tags[c]],energy[tags[e]]))/d
            singles[ij]=rc-doubles[k]
    ref=json.loads((TRACK/'B21-fp-cubic-periods.json').read_bytes())
    for key,x in ref['two_and_four_normal_Dirichlet_keys']:
        if isinstance(key[0],list):
            assert doubles[pairings.index(tuple(map(tuple,key))) ]==Q(x)
        else:assert singles[tuple(key)]==Q(x)
    return u,v,singles,doubles

def physical(u,v):
    data=json.loads((TRACK/'B21-physical-cubic-pair.json').read_bytes())
    assert [str(u),str(v)]==data['full_scalar_periods_over_pi']
    site=json.loads((TRACK/'B21-site.json').read_bytes())
    ps=site['momenta']
    dd=(5,6,7,8,9,0,1,2,3,4,10)
    hs=tuple((i,j) for i in range(11) for j in range(i,11))
    values=[Q(0) for _ in range(128)]
    for j,digest in data['decoded_shard_sha256']:
        blob=gzip.decompress((TRACK/'B21-cubic'/('h%02d.txt.gz'%j)).read_bytes())
        assert hashlib.sha256(blob).hexdigest()==digest
        g=-Q(2,9) if j==66 else Q(2 if hs[j][0]==hs[j][1] else 1)
        for line in blob.splitlines():
            if not line.startswith(b's '):continue
            jj,mask,a,b,c,den=map(int,line.split()[1:])
            assert jj==j
            p=[ps[7][i]+sum(ps[a][i] for a in range(7) if mask&(1<<a)) for i in range(11)]
            length=sum(p[i]*p[dd[i]] for i in range(11))
            values[mask]+=g*length**9*(u*a+v*(b+c))/(81*den)
    assert list(map(str,values))==data['integral_by_first_spinor_boson_mask']
    return dict(masks=len(values),nonzero=sum(bool(v) for v in values),shards=len(data['decoded_shard_sha256']),
                sum_sha256=hashlib.sha256(str(sum(values)).encode()).hexdigest())

def main():
    u,v,s,d=principal()
    receipt=dict(two_rank_three=str((str(u),str(v))),rank_four_singles={str(k):str(x) for k,x in s.items()},
                 rank_four_doubles=list(map(str,d)),CJS=physical(u,v),
                 inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),
                     HERE/'ward_single_cut.py',TRACK/'B21-site.json',TRACK/'B21-physical-cubic-pair.json',
                     TRACK/'B21-fp-cubic-periods.json')})
    print(json.dumps(receipt,indent=2))
    if '--save' in sys.argv:
        (HERE/'three-particle-plane.json').write_text(json.dumps(receipt,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':main()
