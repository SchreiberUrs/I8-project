"""Evaluate the common candidate fill, labelled Bose ratios and exact B-only right inverse."""
from pathlib import Path
from fractions import Fraction as Q
from hashlib import sha256
import json,sys
W=Path(__file__).parent

def check(group):
    path=W/f'B6-{group}-rational-reads-0.json'
    d=json.loads(path.read_bytes())
    h=[[Q(x) for x in row] for row in d['homogeneous']]
    gx=list(map(Q,d['GX']))
    v=[0,12,2,8,0,-5,0,-8]
    hv=[sum(Q(t,504)*a for t,a in zip(v,row)) for row in h]
    extra={}
    if group=='3321':
        a3330=[Q(0),Q(-1512),*[Q(0)]*6,Q(-36)]
        extra['twice_B0_plus_B1_minus_four_A3330']=[str(2*x+y-4*z) for x,y,z in zip(h[0]+gx[:1],h[1]+gx[1:],a3330)]
    else:
        tests=[(x,y) for x,y in zip(h[0]+gx[:1],h[1]+gx[1:]) if x or y]
        ratio=next(y/x for x,y in tests if x)
        assert all(y==ratio*x for x,y in tests)
        extra['labelled_Bose_ratio']=str(ratio)
    result=dict(group=group,source_sha256=sha256(path.read_bytes()).hexdigest(),columns=['h'+str(i) for i in range(8)]+['GX'],v_numerators=v,v_denominator=504,GX=list(map(str,gx)),Dv=list(map(str,hv)),residual=[str(x-y) for x,y in zip(gx,hv)],**extra)
    (W/f'B6-{group}-Q-fill.json').write_text(json.dumps(result,indent=1)+'\n')
    print(result,flush=True)
if __name__=='__main__':
    for group in sys.argv[1:] or ('3321','3111'):check(group)

