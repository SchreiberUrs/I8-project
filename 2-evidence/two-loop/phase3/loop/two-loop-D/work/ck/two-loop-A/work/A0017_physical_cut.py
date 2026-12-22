"""Native 11D physical-cohomology pentagon from the superspace flux torsion.

The calculation uses the dimension-one mixed spinor torsion followed by the
Rarita-Schwinger equation. It sews 128-dimensional gamma-traceless screen
states over Q. The component Pauli numerator is consulted only afterwards.
No spacetime loop integration or two-loop measurement is performed.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
import json
import numpy as np
import physical_gravitino_cut as fixture
from flint import fmpq, fmpq_mat as Mat
from A0016_geometry import DIM, gamma, kernel, pairing, unit


S = fixture.SIG
A = range(11)
I32 = np.eye(32,dtype=np.int64)
ZERO = np.zeros_like(I32)


def generators():
    # The two 5-planes give plus=creation+annihilation and minus=ann-creation.
    ops=[]
    for a in A:
        def column(i):
            if a==10:
                return gamma(10,unit(i))
            c,h=gamma(a%5,unit(i)),gamma(5+a%5,unit(i))
            return [x+y if a<5 else y-x for x,y in zip(c,h)]
        ops.append(np.array([column(i) for i in range(32)],dtype=np.int64).T.copy())
    return ops


G=generators()


@lru_cache(None)
def blade(indices):
    if len(set(indices))<len(indices):
        return ZERO
    if indices!=tuple(sorted(indices)):
        sign=(-1)**sum(a>b for i,a in enumerate(indices) for b in indices[i+1:])
        return sign*blade(tuple(sorted(indices)))
    out=I32
    for a in indices:
        out=out@G[a]
    return out


def mat(a):
    return Mat(a.tolist())


def select(m,rows,cols):
    return Mat(len(rows),len(cols),[m[i,j] for i in rows for j in cols])


def kronecker(m,n):
    return Mat(m.nrows()*n.nrows(),m.ncols()*n.ncols(),
               [m[a,b]*n[i,j] for a in range(m.nrows()) for i in range(n.nrows())
                               for b in range(m.ncols()) for j in range(n.ncols())])


def eye(n):
    return Mat(n,n,[int(i==j) for i in range(n) for j in range(n)])


def scalar(x):
    return fmpq(x.numerator,x.denominator)


def pivots(m):
    rr,rank=m.rref()
    return [next(j for j in range(rr.ncols()) if rr[i,j]) for i in range(rank)]


def factor(m):
    cols=pivots(m)
    left=select(m,list(range(m.nrows())),cols)
    rows=pivots(left.transpose())
    linv=select(left,rows,list(range(len(cols)))).inv()
    right=linv*select(m,rows,list(range(m.ncols())))
    assert left*right==m
    return left,right,rows,linv


def slash(p):
    return sum((S[i]*a*G[i] for i,a in enumerate(p) if a),ZERO.copy())


def physical_screen(k,q):
    kernelW=kernel([[S[i]*p[i] for i in A] for p in (k,q)],11)
    assert len(kernelW)==9
    E=Mat(11,9,[scalar(kernelW[j][i]) for i in A for j in range(9)])
    lowered=Mat(11,9,[S[i]*E[i,j] for i in A for j in range(9)])
    inv=(lowered.transpose()*E).inv()
    U,W,rows,linv=factor(mat(slash(k)))
    assert U.ncols()==16 and W*U==Mat(16,16)
    little=[]
    for v in kernelW:
        world=Mat(32,32)
        for i in A:
            if v[i]:
                world+=S[i]*scalar(v[i])*mat(G[i])
        moved=world*U
        rep=linv*select(moved,rows,list(range(16)))
        assert U*rep==moved
        little.append(rep)
    large=Mat(16,144,[little[j][a,b] for a in range(16) for j in range(9) for b in range(16)])
    embed=Mat(144,16,[sum(inv[i,j]*little[j][a,b] for j in range(9))
                      for i in range(9) for a in range(16) for b in range(16)])
    assert large*embed==9*eye(16)
    projection=eye(144)-embed*large/9
    vectors,covectors,_,_=factor(projection)
    assert vectors.ncols()==128 and covectors*vectors==eye(128)
    left=kronecker(lowered,U)*vectors
    right=covectors*kronecker(inv*lowered.transpose(),W)
    return left,right


@lru_cache(None)
def charge_form():
    return np.array([[pairing(unit(i),unit(j)) for j in range(32)] for i in range(32)],dtype=np.int64)


def flux_vertex(p,pol):
    # The 4! is stripped. In the lower-spinor torsion the 5- and 3-form
    # enter with the same sign. A connection on column spinors is minus its
    # symplectic adjoint: the 5-form retains its sign and the 3-form changes it.
    pieces=[((i,)+tuple(pol),S[i]*v) for i,v in enumerate(p) if v]
    C=charge_form()
    assert np.array_equal(C@C,-I32)
    upper=[]
    for nu in A:
        five,three=ZERO.copy(),ZERO.copy()
        for J,x in pieces:
            five+=x*S[nu]*blade(J+(nu,))
            if nu in J:
                h=J.index(nu)
                three+=2*x*(-1)**h*blade(J[:h]+J[h+1:])
        adj=C@(five+three).T@C
        assert np.array_equal(adj,five-three)
        upper.append(adj)
    raw=[[sum((blade((a,n,b))@upper[n] for n in A),ZERO.copy()) for b in A] for a in A]
    # For a,b disjoint from a single flux blade: -(11-6)+2*4 = 3.
    assert all(np.all(block%3==0) for row in raw for block in row)
    return mat(np.block([[x//3 for x in row] for row in raw]))


def ward_line(p,k,q):
    stacked=np.vstack([slash(p),slash(k),slash(q)])
    ranks=[mat(slash(v)).rank() for v in (p,k,q)]
    diag=mat(stacked).rank()
    assert ranks==[16]*3 and diag==24
    return dict(single=ranks,diagonal=diag,dimension=2**(sum(ranks)//2-diag))


def main():
    p,k=fixture.momenta(fixture.vector({2:3,7:5}))
    assert np.array_equal(blade(tuple(A)),-I32)
    vertices=[flux_vertex(pi,pol) for pi,pol in zip(p,fixture.POLS)]
    triples=[ward_line(p[i],k[i],k[(i+1)%5]) for i in range(5)]
    traces=[]
    for sign in (1,-1):
        q=fixture.vector({2:1,7:sign})
        assert all(fixture.dot(q,v)==0 for v in p)
        assert all(fixture.dot(q,v)!=0 for v in k)
        frames=[physical_screen(ki,q) for ki in k]
        prod=eye(128)
        for i in range(5):
            edge=frames[i][1]*vertices[i]*frames[(i+1)%5][0]
            prod=prod*edge
        result=sum(prod[i,i] for i in range(128))
        traces.append(str(result))
    assert traces==['16307453952','16307453952']
    # Check component translation only after completing both 128-state sews.
    assert all(v==Mat(fixture.pauli(pi,pol)) for v,pi,pol in zip(vertices,p,fixture.POLS))
    return dict(volume=-1,opposite_irrep_trace=-16307453952,
                reference_plus_minus=traces, state_dimension=128,corner_Ward_lines=triples,
                independent_torsion_component_matrix_equalities=5,
                convention="4!, common Pauli and closed Majorana factors stripped, as in A3",
                scope="Factorized on-shell pure-spinor cohomology cut; shared-operator CK trace tested separately.")


if __name__=="__main__":
    print(json.dumps(main(),indent=2))
