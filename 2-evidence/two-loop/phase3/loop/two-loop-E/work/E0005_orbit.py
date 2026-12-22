"""Open-orbit spanning certificate, supplement to E0005_replay.

All operators in the fixed-placement normal tensor depend on lambda and
the projective plane [bar M]. The 55 Lie derivatives span the full
38-dimensional parameter space at the rational representative.
"""
import json
from fractions import Fraction as F
from E0003_contact import AX,PAIRS,blade,coordinates,rref
from E0004_barred import biv


def run():
    l,bar,_,eta,_=coordinates(1)
    m=biv(bar,bar)
    a,b=next((i,j) for i,j in PAIRS if m[i][j])
    left=[];right=[]
    for i,j in PAIRS:
        dl=blade((i,j),l);db=blade((i,j),bar)
        p=biv(bar,db)
        left.append(dl)
        right.append([2*p[u][v]-F(2*m[u][v],m[a][b])*p[a][b] for u,v in PAIRS])
    ranks=[len(rref(z,len(z[0]))[1]) for z in (left,right,[u+v for u,v in zip(left,right)])]
    assert ranks==[23,15,38]
    return dict(eta=str(eta),lie_generators=55,rank_spinor=ranks[0],
                rank_projective_bar_plane=ranks[1],combined_rank=ranks[2],
                isotropy_dimension=55-ranks[2],parameter_dimension=23+15)


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
