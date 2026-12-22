"""A 61-point simultaneous azimuth average for the ten-three-form angular envelope."""
from fractions import Fraction as Q
from math import comb
from functools import cache
from hashlib import sha256
from pathlib import Path
import json,sys
def disk(r):return [(a,b) for a in range(-r,r+1) for b in range(-r,r+1) if abs(a)+abs(b)<=r]
def run(save):
    v=disk(5);f=lambda a,b:(a+11*b)%61
    assert sorted(f(a,b) for a,b in v)==list(range(61));w=disk(10);assert [(a,b) for a,b in w if not f(a,b)]==[(0,0)]
    ex=[(a,b) for a,b in disk(11) if abs(a)+abs(b)==11 and not f(a,b)]
    rec=dict(azimuth_pairs=61,first_angle='2*pi*t/61',second_angle='2*pi*11*t/61',equal_weight='1/61',tested_frequency_count=len(w),minimum_alias_l1=11,first_aliases=ex,moment_matrix_rank_lower_bound=len(v),latitude_orbits=4,principal_latitude_choices_per_orbit=4,frame_averaged_plane_ceiling=976,rank_seven_cubature_sha256=sha256((Path(__file__).resolve().parent/'rank-seven-angular-cubature.json').read_bytes()).hexdigest())
    if save:(Path(__file__).resolve().parent/'angular-azimuth-check.json').write_text(json.dumps(rec,indent=2)+'\n',encoding='ascii')
    print(rec)
if __name__=='__main__':run('--save' in sys.argv)

