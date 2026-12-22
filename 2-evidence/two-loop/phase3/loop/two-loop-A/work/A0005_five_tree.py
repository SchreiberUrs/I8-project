"""Derive the five-graviton subamplitude on the generic three-particle-cut chart.
Three BCFW factorization products are compared as a polynomial identity over Z.
"""
from hashlib import sha256
from math import prod
from pathlib import Path
import json
from A0005_triple_identity import fmpz_mpoly_ctx
from A0005_triple_cut import det


def main():
    ctx = fmpz_mpoly_ctx.get(('a','b','x','y'))
    a, b, x, y = ctx.gens()
    unit = a**0
    r = [(unit,0*unit),(0*unit,unit),(a,b)]
    A, B = (unit,x),(unit,y)
    S = (1+a*a,a*b,a*b,1+b*b)
    # Multiply every shifted square bracket involving A by D=y-x.
    D = y-x
    ah = tuple(y*S[j]-S[2+j] for j in (0,1))
    legs = [(A,ah),(B,None)] + [((-u,-v),(u,v)) for u,v in r]

    def bracket(i,j,side=0):
        return det(legs[i][side],legs[j][side])

    pieces = []
    for i in (2,3,4):
        j,k = (m for m in (2,3,4) if m != i)
        # Left 3-point anti-MHV times right 4-point MHV, divided by s_Ai.
        # Overall <AB>^6 and the common EH sign are factored out.
        num = bracket(0,i,1)*bracket(j,k,1)
        den = D*bracket(0,i)*bracket(j,k)*bracket(i,j)*bracket(i,k)*bracket(1,j)*bracket(1,k)
        pieces.append((num,den))
    ai = [bracket(i,0)*bracket(i,1) for i in (2,3,4)]
    common = prod(d for n,d in pieces)
    lhs = prod(ai)*sum(n*(common//d) for n,d in pieces)
    rhs = sum(ai)*common
    assert lhs == rhs and len(lhs) > 1
    print(json.dumps(dict(script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                          variables=['a','b','x','y'],factorization_terms=3,
                          common_side_monomials=len(lhs),difference_monomials=len(lhs-rhs)),indent=2))


if __name__ == '__main__':
    main()
