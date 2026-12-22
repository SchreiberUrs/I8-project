"""Parity-even CJS supertrace in geometric vacuum gauge, with rational arithmetic."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, permutations, product
from math import factorial, prod

D=11
rank=5
zero=(0,)*rank


def plus(*weights):
    return tuple(map(sum,zip(*weights)))


def double_virtual_weights():
    # Two times the virtual representation, with twice the physical Cartan weights.
    V=[zero]+[tuple(2*s*int(i==j) for i in range(rank))
              for j in range(rank) for s in (-1,1)]
    S=list(product((-1,1),repeat=rank))
    W=Counter()
    for weight in combinations_with_replacement(V,2):
        W[plus(*weight)]+=2
    for deg,coef in ((1,2),(2,-4),(3,2)):
        for weight in combinations(V,deg):
            W[plus(*weight)]+=coef
    W[zero]-=8
    for v,s in product(V,S):
        W[plus(v,s)]-=1
    for s in S:
        W[s]+=3
    return W


def monomial(W,powers):
    degree=sum(powers)
    moment=sum(mult*prod(w**n for w,n in zip(weight,powers))
               for weight,mult in W.items())
    return Q(moment,2**(degree+1)*prod(map(factorial,powers)))


def cycle(inds):
    # A diagonal algebraic curvature with vanishing Ricci sums.
    K=[[0]*D for _ in range(D)]
    for u,v,c in zip(inds,inds[1:]+inds[:1],(1,-1,1,-1)):
        K[u][v]=K[v][u]=c
    return K


def trace_product(mats):
    A=mats[0]
    for B in mats[1:]:
        BT=list(zip(*B))
        A=[[sum(x*y for x,y in zip(row,col)) for col in BT] for row in A]
    return sum(A[i][i] for i in range(D))


def diagonal_curvature_trace(mats):
    # Direct action of each physical kinetic curvature potential on its bundle.
    n=len(mats)
    pairs=list(combinations(range(D),2))
    assert all(all(sum(row)==0 for row in K) for K in mats)
    gravity=(-2)**n*trace_product(mats)+sum(prod(2*K[i][j] for K in mats) for i,j in pairs)
    def form(p):
        return sum(prod(-2*sum(K[i][j] for i,j in combinations(I,2)) for K in mats)
                   for I in combinations(range(D),p))
    bosform=form(3)-2*form(2)
    fermion=-16*(-1)**n*trace_product(mats)
    return gravity,bosform,fermion


def box_qminus2(s,t):
    # The tangential d^10 ell / pi^5 Gaussian, four scalar denominators.
    return Q(2*s*s+s*t+2*t*t,5040)


def main():
    W=double_virtual_weights()
    cases=0
    high={}
    # Exhaust the Weyl monomial orbits. Individual sign reversals kill odd exponents.
    for h in combinations_with_replacement(range(5),rank):
        if sum(h)>4:
            continue
        powers=tuple(2*j for j in reversed(h))
        c=monomial(W,powers)
        if sum(h)<4:
            assert c==0
        else:
            high[powers]=c
        cases+=1
    assert high[(8,0,0,0,0)]==Q(1,256)
    assert high[(6,2,0,0,0)]==-Q(1,64)
    print("Cartan orbits",cases,"degree-eight character",high)
    A=cycle([0,1,3,2])
    B=cycle([1,2,5,4])
    C=cycle([2,3,4,0])
    H=[[A[i][j]+2*B[i][j]-C[i][j] for j in range(D)] for i in range(D)]
    for n in (1,2,3):
        for mats in product((A,B,C,H),repeat=n):
            assert sum(diagonal_curvature_trace(mats))==0
    assert diagonal_curvature_trace([A]*4)==(576,320,-512)
    nonzero=0
    for mats in combinations_with_replacement((A,B,C,H),4):
        vals={sum(diagonal_curvature_trace([mats[i] for i in perm]))
              for perm in permutations(range(4))}
        assert len(vals)==1
        nonzero+=bool(vals.pop())
    assert nonzero
    print("sector traces at four identical Weyl potentials",diagonal_curvature_trace([A]*4))
    for s,t in product(range(-3,4),repeat=2):
        u=-s-t
        val=sum(box_qminus2(a,b) for a,b in ((s,t),(t,u),(u,s)))
        assert val==Q(s*s+t*t+u*u,1440)
    print("quartic ordering tests",nonzero,"nonzero multisets; crossed box coefficient 1/1440")


if __name__=="__main__":
    main()
