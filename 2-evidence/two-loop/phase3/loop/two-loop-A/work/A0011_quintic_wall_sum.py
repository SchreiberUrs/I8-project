"""Signed rational outer contours for both quintic starts at raised k1 B0."""
from A0011_quintic_walls import allwalls,signed,pure,expr_pure,Q,F,br,rays
from A0011_outer_bound import main as pure_bounds
from A0010_verify_matrix import W,controls
from replay_A0010 import digest
from pathlib import Path
import json
def main():
    controls();rows=[];tot=[]
    for j in (4,5,6):
        lo=allwalls(j,0);hi=allwalls(j,1);assert [a for a,v in lo]==[a for a,v in hi]
        r=[]
        for (A,v),(B,w) in zip(lo,hi):
            controls();sample=signed(A,j)
            r.append(dict(quartic=A,minimal=v,first_velocity=w,physical_component=sample))
        rows.append(r);tot.append([sum(Q(q[key]) for q in r) for key in ('minimal','first_velocity')])
    return dict(gs_hard_pairs_and_triples_zero=True,E_by_mark=[list(map(str,z)) for z in tot],
       E_common_minus_marked=list(map(str,map(sum,zip(*tot)))),partitions=rows,sha256={p.name:digest(p) for p in
       (Path(__file__),W/'A0011_quintic_walls.py',W/'A0011_outer_toric.py',W/'A0011-mhv-global.json',W/'A0011-wall-audit.json')})
if __name__=='__main__':print(json.dumps(main(),indent=1))

