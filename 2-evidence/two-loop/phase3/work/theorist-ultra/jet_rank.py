"""Positive physical moment sequences and exact Hankel checks for two-wave CJS jets."""
from fractions import Fraction as Q
from hashlib import sha256
from math import factorial, prod
from pathlib import Path
from two_wave_jump import scalar_weight


def rising(x,j):
    return prod(x+i for i in range(j))


def seq(j,b):
    return factorial(j)*scalar_weight(j+b)/scalar_weight(b)*4**j


def det(matrix):
    A=[row[:] for row in matrix]
    value=Q(1)
    for i in range(len(A)):
        pv=A[i][i]
        if not pv:
            raise ArithmeticError("lost positive leading minor")
        value*=pv
        for r in range(i+1,len(A)):
            q=A[r][i]/pv
            for c in range(i+1,len(A)):
                A[r][c]-=q*A[i][c]
    return value


def main():
    expected="52d5d28819c0016bad9105b11a76547f62e4f6003c6ac5aa56883c8c140b80f7"
    assert sha256((Path(__file__).resolve().parent/"two_wave_jump.py").read_bytes()).hexdigest()==expected
    for b in (5,6):
        for j in range(17):
            moment=prod(rising(Q(a),j)/rising(Q(c),j) for a,c in
                        ((1,b-1),(b+1,Q(2*b+3,2)),(b+1,b+2)))
            assert seq(j,b)==moment
        minors=[det([[seq(i+j,b) for j in range(n)] for i in range(n)]) for n in range(1,8)]
        assert all(d>0 for d in minors)
        print("heat index",b,"first 3 normalized moments",[seq(j,b) for j in range(3)],
              "first nontrivial determinant",minors[1],"rank >= 7 by exact elimination")


if __name__=="__main__":
    main()
