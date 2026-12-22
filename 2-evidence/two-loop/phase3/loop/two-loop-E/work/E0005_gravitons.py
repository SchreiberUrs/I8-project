"""Nonzero twelve-theta coefficient for four genuine massless gravitons.

Uses the lowest Harnad-Shnider graviton wave in 2305.19898, independently
as a sparse exterior form in all 32 theta slots. The four-wave product is
formed before polarizing the external attachments of the loop word.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
import json
import numpy as np
from E0003_contact import coordinates
from E0005_external import kinematics
from E0005_jets import AX,C,G,SIG,mat
from E0005_symbols import linearpoly,wedge


def run():
    lam=np.asarray(coordinates(1)[0],dtype=np.int64)
    Y=[linearpoly(lam@C@g,0) for g in G]
    Z=[[linearpoly(-lam@C@mat((a,c)),0) if a!=c else {} for c in AX] for a in AX]
    waves=[]
    momenta=kinematics()
    # Last diagonal polarization is twice the traceless sum, since S_88=-1.
    hs=[{(8,9):1,(9,8):1},{(0,9):1,(9,0):1},{(0,6):1,(6,0):1},{(8,8):2,(10,10):2}]
    total={0:1}
    for h,p in zip(hs,momenta):
        assert all(sum(h.get((a,b),0)*p[a] for a in AX)==0 for b in AX)
        assert sum(SIG[a]*h.get((a,a),0) for a in AX)==0
        assert all(h.get((b,c),0)==h.get((c,b),0) for b in AX for c in AX)
        # A curvature component R_{pdir,b,pdir,c} is proportional to
        # the chosen transverse polarization with pdir=5 and p_5 nonzero.
        assert p[5] and all(5 not in idx for idx in h)
        wave=defaultdict(int)
        for (b,c),v in h.items():
            for a in AX:
                for mask,x in wedge(wedge(Y[a],Y[b]),Z[a][c]).items():
                    wave[mask]-=int(SIG[a])*v*x
        wave={m:x for m,x in wave.items() if x}
        assert wave
        waves.append(wave)
        total=wedge(total,wave)
    slots=(8,15,16,17,19,24,25,26,27,28,29,30)
    mask=sum(1<<i for i in slots)
    value=F(-3,8)**4*total[mask]
    assert value==F(-81,32) and len(total)==96
    # Odd-wave ordering: an adjacent wave exchange flips the oriented coefficient.
    reflected=wedge(wedge(wedge(waves[1],waves[0]),waves[2]),waves[3])
    assert reflected=={m:-v for m,v in total.items()}
    return dict(nonzero_theta_three_components=list(map(len,waves)),two_plane_momentum_basis_t=1,
                transverse_traceless_h=[[[i,j,w] for (i,j),w in row.items()] for row in hs],
                nonzero_product_theta12_coefficients=len(total),theta_slots=slots,
                ordered_product=str(value),swapped_legs_1_2=str(-value),
                scope="local physical wave coefficient before the remaining zero-mode integration")


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
