"""Orient the 3321 outer mid-first correction using physical 5D sewing in ordinary units."""
from B6_gx_absolute import component,det
from B6_wall_symbol import words
from B6_gx_wallfive import coeff
from B6_central3321 import FLAGS
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from pathlib import Path
from math import prod
import json
def run():
    # For one paired flavour the two missing soft indices each occur at low or mid.
    choices=[(0,0),(0,3),(3,0),(3,3)]
    def word(a,b):return sum((1,0,3,2)[int(j!=a)+2*int(j!=b)]<<(2*j) for j in range(4))
    checks=[]
    for h in range(3):
        for ids in combinations_with_replacement(range(4),4):
            w=[word(*choices[q]) for q in ids];actual,formula=component((h,3,6),w)
            assert formula and actual==-formula,(h,ids,actual,formula)
        checks.append(35)
    # The mid attachment is purely psi on the extreme cuts. Other marked
    # ordinary pieces are unchanged when converting to the common low-first order.
    row=[Q(sum(v*(-1)**p[3] for p,v in words(r,4).items() if p[0]+p[3]==8),840) for r in (0,1)]
    assert row==[4,-44]
    allflags=[]
    for rs in FLAGS:
        fh=coeff((rs[1],rs[2]))[4];assert fh==4
        val=[]
        for h,p in enumerate(((1,0),(0,1),(-1,-1))):
            e,d=det(p,rs[0]),det(p,rs[3])
            # mass m=c_e s_e+c_d s_d, with c=-[p,r]. Use a lift of
            # its leading numerator N=A s_e^4. Its common e-first
            # coefficient is zero. Its d-first coefficient is -A*c_d/c_e^2.
            ce,cd=-e,-d;A=[-fh*u*e**4 for u in row]
            val.append([q*cd/ce**2 for q in A])
        qq=[sum(q[j] for q in val) for j in (0,1)]
        C=sum(det(p,rs[0])**2*det(p,rs[3]) for p in ((1,0),(0,1),(-1,-1)))
        assert qq==[16*C,-176*C];allflags.append(dict(C=C,by_hard=[[str(v) for v in z] for z in val],total=list(map(str,qq))))
    out=dict(exact_component_controls=checks,ordinary_row=list(map(str,row)),flags=allflags)
    Path(__file__).with_name('B6-3321-wall-correction.json').write_text(json.dumps(out,indent=1)+'\n')
    print(out)
if __name__=='__main__':run()
