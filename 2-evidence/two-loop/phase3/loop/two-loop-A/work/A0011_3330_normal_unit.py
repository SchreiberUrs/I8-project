"""Transport B7's actual compact 3330 velocity row to the unit parallel direction.
The joint tensor with one auxiliary copy of the velocity embedded in exterior
degree two has equal low occupancy and high holes and can be transported by
the existing literal real-to-complex map. The split-frame left inverse then
removes the auxiliary exterior factor."""
from A0011_transverse_rows import controls,W,bw,read,digest
from B6_compact_3321 import geometry
from B6_unit_3321 import unit
from B7_small_velocity import normal_projection
from A0011_normal_coordinates import convert_unit
from collections import Counter
from fractions import Fraction as Q
from flint import fmpq_mat
from pathlib import Path
import json
def main():
    controls();doc=read(bw/'B7-3330-high.json');om,_=geometry();mixed=Counter()
    for ch,w,v in doc['terms']:
        if ch<0:continue
        assert not w&255
        for m,c in om[ch].items():mixed[w+m]+=int(6*Q(v))*c
    z=unit(mixed);masks,A,R,C=normal_projection()
    high=sorted({k>>8 for k in z});U=fmpq_mat([[z.get(m+(h<<8),0) for h in high] for m in masks])
    coeff=R*U;assert A*coeff==U
    v={h:Q(str(coeff[6,j]))/6 for j,h in enumerate(high) if coeff[6,j]}
    baseline=(1<<24)-1;expected={baseline^(3<<(2*f)):Q(1,6) for f in range(4)};assert v==expected,(v,expected)
    # Identify the raw raised high polarizations relative to its all-second screen.
    from B6_ordinary_3321 import specs
    out=[]
    for h,c in ((baseline,Q(1)),*v.items()):
        words=[];sg=1
        for f in range(4):
            g=sum(((h>>(8*j+2*f))&3)<<(2*j) for j in range(3));sp=specs(0,g,f)
            sel=[r for r in sp.T if not any(r[2:])];assert len(sel)==1
            k,a,*_=sel[0];words.append(int(k));sg*=int(a)
        # All occupations in these five terms are even, so the outer graded
        # interleaving in encode_seed is positive.
        out.append(dict(high=h,coefficient=str(c*sg),words=words))
    assert out[0]['words']==[169]*4 and all(sorted(v['words'])==[165,169,169,169] for v in out[1:]),out
    return dict(physical_parallel_star_coefficients={str(k):str(v) for k,v in v.items()},ordinary_endpoint=out,
      physical_trace_over_seven='7 copies of unit parallel channel when the low contour stays in the original four-plane',
      inputs={p.name:digest(p) for p in (Path(__file__),bw/'B7-3330-high.json',bw/'B6_unit_3321.py',bw/'B7_small_velocity.py',W/'A0011-normal-metric.json')})
if __name__=='__main__':print(json.dumps(main(),indent=1))
