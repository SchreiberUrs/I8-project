"""Verify the quintic marked-low Cauchy extraction in three angular coordinates."""
from A0011_low_quintic import one,controls,W,Q,digest
from itertools import product
from pathlib import Path
import json
def main():
    controls();out=[]
    for beta,ref in [(1,(2,-7)),(2,(3,5)),(-2,(4,9))]:
        vals=[]
        for i in (0,1,2,4,5,6):
            controls();vals.append(one(i,beta,ref))
        e=[sum(Q(v['E'][k]) for v in vals) for k in (0,1)]
        h=[[sum(Q(v['H'][j][k]) for v in vals) for k in (0,1)] for j in (0,1)]
        assert h==[[0,-53248],[193536,251904]],(beta,h)
        out.append(dict(angular_chart=beta,spinor_reference=ref,roots=vals,gs=['0','0'],E=list(map(str,e))))
    assert len({tuple(v['E']) for v in out})==1,[v['E'] for v in out]
    return dict(charts=out,marked_minimal=out[0]['E'][0],marked_first_velocity=out[0]['E'][1],sha256={p.name:digest(p) for p in
        (Path(__file__),W/'A0011_low_quintic.py',W/'A0011_mhv_global.py',W/'A0011-mhv-global.json',W/'A0011-low-mhv.json')})
if __name__=='__main__':print(json.dumps(main(),indent=1))

