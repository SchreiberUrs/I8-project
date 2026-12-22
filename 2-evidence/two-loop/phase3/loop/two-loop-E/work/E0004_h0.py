"""Fix the scalar-leg convention by the full r=0 printed rotation formula.
The rotated smooth fixture has nonzero R0 Psi; at a translation that test
alone cannot fix the relative scalar sign.
"""
import json
from fractions import Fraction as F
from random import Random
from E0003_contact import AX,SIG,mv,scalar
from E0004_barred import setup,bil


def test(t,tilted,plane):
    l,b,eta,ml,mb,B,_=setup(t,tilted)
    a0,a1=plane
    A={(a0,a1):1,(a1,a0):-1}
    def contraction(one,two,u,v):
        # i_lambda [(lambda Gamma_one theta)(theta Gamma_two theta)].
        Y=lambda w:bil(l,one,w)
        G=lambda x,y:2*bil(x,two,y)
        return Y(l)*G(u,v)-Y(u)*G(l,v)+Y(v)*G(l,u)
    rng=Random(301)
    first=None
    for z in range(4):
        u=[rng.randrange(-3,4) for _ in range(32)]
        v=[rng.randrange(-3,4) for _ in range(32)]
        terms=[[0]*11 for _ in range(6)]
        for m in AX:
            for (i,j),c in A.items():
                if m==i:
                    terms[0][m]-=c*sum(ml[a][k]*2*bil(u,(a,k,j),v) for a in AX for k in AX)
                terms[1][m]-=16*c*SIG[m]*(bil(l,(i,),u)*bil(l,(m,j),v)
                                          -bil(l,(i,),v)*bil(l,(m,j),u))
                if j==m: terms[2][m]-=4*c*contraction((i,),(),u,v)
                terms[3][m]+=8*c*SIG[m]*contraction((m,i,j),(),u,v)
                terms[4][m]+=4*c*sum(SIG[m]*SIG[k]*contraction((m,k),(i,j,k),u,v) for k in AX)
                terms[5][m]-=4*c*sum(SIG[m]*SIG[k]*contraction((i,k),(m,j,k),u,v) for k in AX)
        rhs=mv(ml,[sum(4*c*bil(u,(a,i,j),v) for (i,j),c in A.items()) for a in AX])
        cols=[mv(ml,mv(B,g)) for g in terms]
        for k in AX:
            row=[x[k] for x in cols]+[rhs[k]]
            assert sum(row)==0
            if first is None and row[0]:
                first=dict(index=k,R0Psi=str(row[0]),qH0=str(sum(row[1:-1])),
                           eight_Phi=str(row[-1]),reversed_scalar_residual=str(-2*row[0]))
    if tilted: assert first
    return dict(t=t,tilted=tilted,rotation=plane,theta_slot_pairs=4,first_nontrivial=first)


if __name__=="__main__":
    print(json.dumps([test(2,False,(0,10)),test(2,True,(0,10)),test(1,True,(5,10))],indent=2))
