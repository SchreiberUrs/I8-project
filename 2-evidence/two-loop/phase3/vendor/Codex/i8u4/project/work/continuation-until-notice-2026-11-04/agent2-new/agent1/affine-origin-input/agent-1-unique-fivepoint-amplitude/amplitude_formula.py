"""Finite rational coefficient functions for the report's three Ward generators.

Use exact Fractions (or another characteristic-zero field). lam and tilde are
five rows of length two, with sum_i lam_i outer tilde_i = 0. No Grassmann
expansion is needed: the report specifies U0, UPhi and U8 explicitly.
"""
from fractions import Fraction

def bracket(v,i,j):
    return v[i][0]*v[j][1]-v[i][1]*v[j][0]

def matmul(A,B):
    return [[sum(A[i][k]*B[k][j] for k in range(2)) for j in range(2)] for i in range(2)]

def data(lam,tilde):
    s=lambda i,j:bracket(lam,i,j)*bracket(tilde,j,i)
    def entries(a,b,c,d,e):
        x1,x2,x3,x4,x5=s(a,b),s(b,c),s(c,d),s(d,e),s(e,a)
        return (x3*(-x1*(x1+2*x2+x3)+x3*x4+x4*x4)+x1*x5*(x1+x5),
                -s(a,c)*s(b,d)*(x1+x2+x3+x4+x5))
    m11,m12=entries(0,1,2,3,4)
    m22,m21=entries(0,2,1,3,4)
    M=[[m11,m12],[m21,m22]]
    S=[[s(0,1)*(s(0,2)+s(1,2)),s(0,1)*s(0,2)],
       [s(0,1)*s(0,2),s(0,2)*(s(0,1)+s(1,2))]]
    P3=sum(s(i,j)**3 for i in range(5) for j in range(i+1,5))
    D6=m11*m22-m12*m21
    return M,S,P3,D6

def parketaylor(lam,order):
    denominator=1
    for i,j in zip(order,order[1:]+order[:1]):
        denominator*=bracket(lam,i,j)
    return 1/denominator

def H(lam,tilde,power):
    M,S,_,_=data(lam,tilde)
    B=S
    for _ in range(power):B=matmul(B,M)
    left=[parketaylor(lam,p) for p in [(0,1,2,4,3),(0,2,1,4,3)]]
    right=[parketaylor(lam,p) for p in [(0,1,2,3,4),(0,2,1,3,4)]]
    return sum(left[i]*B[i][j]*right[j] for i in range(2) for j in range(2))

def coefficients(lam,tilde,c=1,g3=1,nu=1,volume_ratio=1):
    # Exact rationals for integer or rational data; use H directly for other fields.
    lam=[[Fraction(v) for v in row] for row in lam]
    tilde=[[Fraction(v) for v in row] for row in tilde]
    c,g3,nu,volume_ratio=map(Fraction,(c,g3,nu,volume_ratio))
    assert all(sum(lam[i][a]*tilde[i][b] for i in range(5))==0 for a in range(2) for b in range(2))
    _,_,P3,D6=data(lam,tilde)
    return {'f0':c*g3*nu*H(lam,tilde,2),
            'fPhi':7*c*g3*nu*volume_ratio*P3,
            'f8':c*g3*nu*H(tilde,lam,2),
            'P3':P3,'D6':D6}

if __name__=='__main__':
    # Generic dense-chart example, away from the physical poles.
    x,y,a,b,c0=2,3,5,7,11
    lam=[(1,0),(0,1),(1,1),(1,x),(1,y)]
    tilde=[(-b-a,-c0-1),(-b-x*a,-c0-y),(b,c0),(a,0),(0,1)]
    import json
    print(json.dumps({k:str(v) for k,v in coefficients(lam,tilde).items()},indent=2))
