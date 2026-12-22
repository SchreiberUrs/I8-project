"""Rational finite-radius projectors for tree residue matching; no amplitudes are integrated."""
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
from math import prod
import json

W=Path(__file__).resolve().parent
def coeff_mul(a,b):
    c=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j]+=x*y
    return c

def main():
    spec=W/'B9-compact-modes.json'
    doc=json.loads(spec.read_bytes());g2=set(doc['powers']['2']);g3=set(doc['powers']['3'])
    assert g2=={-52,-32,8,28} and g3=={-50,-30,14,34}
    for g in (2,3):
        source={0,-2,-4} if g==2 else {0,-6}
        for r in (r for r in doc['cases'] if r['genus']==g):
            for e in (v for v in r['cert'] if v.get('power')):
                assert len(e['power'])==1
                exponent=int(e['power'][0])
                assert exponent not in source and -2*g-exponent not in source|{exponent}
    allpowers=({a+b for a in {0,-2} for b in {0,-2,-4}|g2}|{0,-6}|g3)
    assert allpowers=={0}|set(doc['filter_roots'])
    ratio=Q(17,16);first=Q(2)
    weights=[Q(1)]
    for k in sorted(allpowers-{0}):
        x=ratio**k;weights=coeff_mul(weights,[-x/(1-x),1/(1-x)])
    radii=[first*ratio**j for j in range(len(weights))]
    assert all(sum(c*r**k for c,r in zip(weights,radii))==int(k==0) for k in allpowers)
    points=list(map(Q,(2,3,4,5)));coord=[1/r**2 for r in points]
    small=[prod(-u/(x-u) for u in coord if u!=x) for x in coord]
    assert all(sum(c*r**k for c,r in zip(small,points))==int(k==0) for k in (0,-2,-4,-6))
    assert Q(8,8505)/Q(4,45)==Q(2,189)
    src={'https://arxiv.org/pdf/1510.01667v2':'0af82f996e155e4e717e7400b70380453b070a3af477747a6439aa8dae0c2449',
         'https://arxiv.org/pdf/1308.6567v3':'0f20ce2c75ad1c8c163c7a5c2e48367755ace8f0cf22ebe876a129e25d1b085a',
         'https://arxiv.org/pdf/1405.6226v2':'9231c7eaa108070b7dff92c26e81f422ee9c08edfbe16387ecbe31e5248e6f46'}
    out=W/'B9-radius-filter.json'
    out.write_text(json.dumps(dict(universal=dict(powers=sorted(allpowers),radii=list(map(str,radii)),weights=list(map(str,weights))),
        with_NS_reflection=dict(powers=[0,-2,-4,-6],radii=list(map(str,points)),weights=list(map(str,small))),
        normalized_primary='4/45',secondary_over_primary_per_zeta3='2/189',references=src,
        inputs={f.name:sha256(f.read_bytes()).hexdigest() for f in (Path(__file__),spec,W/'B9-string-projection.json',W/'B9-lower-physical.json')}),
        separators=(',',':'))+'\n',encoding='utf-8')
    print('universal',len(weights),'reflection',list(map(str,small)),sha256(out.read_bytes()).hexdigest())
if __name__=='__main__':main()
