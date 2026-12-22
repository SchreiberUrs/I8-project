"""Extreme-gauge quintic contribution to the B1 raised-low gravitino."""
from A0011_B1_low_spinor import actual,W,bw,controls,digest,Q
from A0011_low_quintic import one,cut
from A0011_velocity_source import make
from pathlib import Path
import json
def main():
    controls();cf=make(cut,[],dict(terms=actual));evaluate=make(one,[],dict(cut=cf));out=[]
    for beta,ref in ((1,(2,-7)),(2,(3,5)),(-2,(4,9))):
        roots=[]
        for i in (0,1,2,4,5,6):
            controls();roots.append(evaluate(i,beta,ref))
        e=[sum(Q(v['E'][k]) for v in roots) for k in (0,1)]
        h=[[sum(Q(v['H'][j][k]) for v in roots) for k in (0,1)] for j in (0,1)]
        assert h==[[0,-159744],[580608,755712]],h
        out.append(dict(angular_chart=beta,reference=ref,roots=roots,E=list(map(str,e))))
    assert len({tuple(v['E']) for v in out})==1
    return dict(GS=[0,0],E=out[0]['E'],charts=out,inputs={p.name:digest(p) for p in
       (Path(__file__),W/'A0011_low_quintic.py',W/'A0011_mhv_global.py',W/'A0011-B1-low-spinor.json',
       bw/'B6-3321-r1-c0.npy')})
if __name__=='__main__':print(json.dumps(main(),indent=1))
