"""Raised-low gravitino piece of B1, prior to the missing graviton and wall.
All 24 literal exterior terms carry the extreme y polarization."""
from A0011_low_mhv import run,terms as original,unpack,bw,W,read,controls,np,Q
from A0011_velocity_source import make
from functools import cache
from pathlib import Path
from replay_A0010 import digest
import json
@cache
def actual():return [(unpack(int(k)),Q(int(v),840)) for k,v in np.load(bw/'B6-3321-r1-c0.npy',allow_pickle=False)]
def main():
    controls();oo=dict(original());assert {c/oo[k] for k,c in actual()}=={Q(3),Q(-3)}
    fun=make(run,[],dict(terms=actual));rows=[]
    for beta in (1,2,-2):
        v=fun(beta,[(0,0),(0,0),(0,1)]);rows.append([[r[3] for r in v[0]],[r[5] for r in v[1]]])
    assert rows.count(rows[0])==3
    return dict(charts=[1,2,-2],minimal_and_higher_h0_h1=rows[0],
       reference_GX_and_other_six_zero_on_extreme=True,inputs={p.name:digest(p) for p in
       (Path(__file__),W/'A0011_low_mhv.py',bw/'B6-3321-r1-c0.npy',W/'A0011-low-mhv.json')})
if __name__=='__main__':print(json.dumps(main(),indent=1))
