"""True finite two-CS subflow with two kinetic F_{kbbb} volume contacts.
k=h-b is the momentum complement. External momenta and waves are barred.
Polynomial arithmetic over Z; only one derivative with respect to tr(k) is needed.
"""
from fractions import Fraction as Q
from math import factorial as fac
from functools import cache
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import sys,json
from A0004_tensor import radial
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'work/order2-explicit/runtime-local'))
from flint import fmpz_mpoly_ctx

def numerator(same):
    ctx=fmpz_mpoly_ctx.get(('A','B','C','u','v'))
    A,B,C,u,v=ctx.gens()
    alpha=A*u;beta=0*A if same else B*v
    U=A*B+B*C+A*C
    H=(B+C)*alpha**2+2*C*alpha*beta+(A+C)*beta**2
    F=(alpha+beta)*U-H
    J=-A*((B+C)*alpha+C*beta)-B*(C*alpha+(A+C)*beta)
    Z=B+C if same else C
    mean=4200*Z**2*(H if same else H+J)
    if same: mean+=6300*Z*U**2
    return F**9*(23100*Z**2*F-10*mean)

def integrate(same):
    poly=numerator(same)
    collapse=defaultdict(Q)
    for exp,c in poly.terms():
        a,b,d,i,j=map(int,exp)
        if same:
            assert not j
            widths=(3,1,1);frac=Q(1,(i+1)*(i+2))
        else:
            widths=(2,2,1);frac=Q(1,(i+1)*(j+1))
        aa,bb,dd=(k+t for k,t in zip((a,b,d),widths))
        assert aa+bb+dd==37
        collapse[aa,bb,dd]+=int(c)*frac
    res=sum(val*fac(a-1)*fac(b-1)*fac(c-1)*radial(37,a,b,c)
            for (a,b,c),val in collapse.items())/fac(10)
    assert res
    return res,len(poly),len(collapse)

def unmarked():
    a,pa,ra=integrate(True); b,pb,rb=integrate(False)
    # coefficient of q/eps; q=-2 eps; 6 placements each; theta -1/12
    pre=-Q(1,12)*6*(a+b)
    return -2*pre,dict(same_q_residue=str(a),distinct_q_residue=str(b),
                       q_pole_with_symmetry=str(pre),finite_over_pi=str(-2*pre),
                       schwinger_monomials=[pa,pb],radial_records=[ra,rb])

if __name__=='__main__':print(json.dumps(unmarked()[1],indent=2))
