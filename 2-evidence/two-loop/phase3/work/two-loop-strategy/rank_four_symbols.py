"""Four-longitudinal-direction test. Symmetric determinant-square symbols and pair Ward reads."""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import factorial, prod
import os
import sys

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np

P = int(os.environ.get('I8_STRATEGY_PRIME', '1009'))


def partitions(n, least=1):
    if n == 0:
        yield ()
    for k in range(least, n + 1):
        for tail in partitions(n - k, k):
            yield (k, *tail)


def symbol_dimension(j):
    m, degree = 2*j+3, 2*j
    value = Fraction()
    for cycles in partitions(m):
        h = [1] + [0]*(degree+3)
        for length in cycles:
            for q in range(length, len(h)):
                h[q] += h[q-length]
        h = [h[0]] + [h[q]-h[q-1] for q in range(1, len(h))]
        character = 0
        for perm in permutations(range(4)):
            sign = (-1)**sum(perm[i] > perm[k] for i, k in combinations(range(4), 2))
            character += sign*prod(h[q] if q >= 0 else 0 for q in
                                  (degree - i + perm[i] for i in range(4)))
        value += Fraction(character, prod(l**n*factorial(n) for l, n in Counter(cycles).items()))
    return value


def positive_dimension(m, k):
    """Weyl multiplicities in the four Koszul terms and the positive quotient."""
    size = k + 4
    character = np.zeros((m+1, size, size, size, size), dtype=np.int64)
    character[0, 0, 0, 0, 0] = 1
    for weight in product(range(size), repeat=4):
        if not 2 <= sum(weight) <= 4*k-2*(m-1):
            continue
        source = tuple(slice(0, size-v) for v in weight)
        target = tuple(slice(v, size) for v in weight)
        for count in range(1, m+1):
            character[(count,)+target] += character[(count-1,)+source]
    rho = (3, 2, 1, 0)
    terms = []
    for exterior in range(5):
        number = 0
        for perm in permutations(rho):
            sign = (-1)**sum(perm[a] < perm[b] for a,b in combinations(range(4), 2))
            for chosen in combinations(range(4), exterior):
                weight = tuple(k+rho[i]-perm[i]-(i in chosen) for i in range(4))
                if min(weight) >= 0:
                    number += sign*int(character[(m,)+weight])
        terms.append(number)
    return terms, sum((-1)**i*x for i,x in enumerate(terms))


@cache
def fours(m):
    return np.asarray(list(combinations(range(m), 4)), dtype=int)


def determinants(points, modulus=P):
    a, b, c, d = (points[idx] for idx in fours(len(points)).T)
    def two(x, y, i, j):
        return x[:, i]*y[:, j] - x[:, j]*y[:, i]
    terms = ((0, 1, 2, 3, 1), (0, 2, 1, 3, -1), (0, 3, 1, 2, 1),
             (1, 2, 0, 3, 1), (1, 3, 0, 2, -1), (2, 3, 0, 1, 1))
    result = sum(s*two(a,b,i,j)*two(c,d,k,l) for i,j,k,l,s in terms)
    return result % modulus if modulus else result


@cache
def orbit_groups(m, positive):
    sets = [sum(1 << int(i) for i in a) for a in fours(m)]
    groups = defaultdict(list)
    if m == 7:
        for i,j in combinations_with_replacement(range(len(sets)), 2):
            a,b = sets[i],sets[j]
            if not positive or (a|b).bit_count()==m:
                groups[(a&b).bit_count(),].append((i,j))
    elif m == 9:
        for i,j,k in combinations_with_replacement(range(len(sets)), 3):
            a,b,c = sets[i],sets[j],sets[k]
            if not positive or (a|b|c).bit_count()==m:
                key = (*sorted(((a&b).bit_count(), (a&c).bit_count(), (b&c).bit_count())),
                       (a&b&c).bit_count())
                groups[key].append((i,j,k))
    return [(key,np.asarray(groups[key],dtype=np.int32).T) for key in sorted(groups)]


def symbols(x, positive=True, modulus=P):
    squares = determinants(x, modulus)**2
    if modulus:
        squares %= modulus
    if len(x)==5:
        assert (squares == squares[0]).all()
        return squares[:1]
    values=[]
    for _,idx in orbit_groups(len(x),positive):
        term=np.prod(squares[idx],axis=0)
        if modulus:
            values.append(int((term % modulus).sum()) % modulus)
        else:
            assert int(np.max(squares))**len(idx)*idx.shape[1] < 2**63
            values.append(int(term.sum()))
    return np.array(values,dtype=np.int64)


def ward_rows(x, w, modulus=P):
    rows = []
    for i,j in combinations(range(len(x)),2):
        a,b=x[i],x[j]
        v=w[i]-w[j]
        for u,t,s in combinations(range(4),3):
            rows.append((a[u]*b[t]-a[t]*b[u])*v[s]+(a[t]*b[s]-a[s]*b[t])*v[u]
                        +(a[s]*b[u]-a[u]*b[s])*v[t])
    values = np.asarray(rows,dtype=np.int64 if modulus else object)
    return values % modulus if modulus else values


def attach(x, mixed, positive=True, modulus=P):
    n=len(x)
    count=4 if mixed else 2
    choices=combinations(range(n),count)
    # At n=8 both mixed daughters are quintic. Use one of I,I^c.
    if n==8 and mixed:
        choices=(item for item in choices if item[0]==0)
    w=None
    for I in choices:
        J=[j for j in range(n) if j not in I]
        h=x[list(I)].sum(axis=0)
        target=symbols(np.vstack([x[J],h]),positive,modulus)
        if mixed:
            target=target*symbols(np.vstack([x[list(I)],-h]),modulus=modulus)[0]
            if modulus:
                target %= modulus
        if w is None:
            w=np.zeros((n,4,len(target)),dtype=np.int64 if modulus else object)
        w[list(I)]+=h[:,None]*target[None,:]
    return ward_rows(x,w,modulus)


def echelon(A):
    A=A.copy()%P
    rank=0
    pivots=[]
    for c in range(A.shape[1]):
        nz=np.flatnonzero(A[rank:,c])
        if not len(nz):
            continue
        k=rank+nz[0]
        A[[rank,k]]=A[[k,rank]]
        A[rank]=A[rank]*pow(int(A[rank,c]),-1,P)%P
        scale=A[:,c].copy()
        scale[rank]=0
        A=(A-scale[:,None]*A[rank])%P
        pivots.append(c)
        rank+=1
        if rank==len(A):
            break
    return A[:rank],pivots


def sample(n, seed):
    rng=np.random.default_rng(seed)
    x=rng.integers(-3,4,(n,4),dtype=np.int64)
    x[-1]=-x[:-1].sum(axis=0)
    return x


def signed(x):
    return int((x+P//2)%P-P//2)


def run():
    print("dimensions",[symbol_dimension(i) for i in (1,2,3)],flush=True)
    assert [symbol_dimension(i) for i in (1,2,3)]==[1,4,79]
    assert positive_dimension(7,4)==([2,1,0,0,0],1)
    assert positive_dimension(9,6)==([33,28,5,0,0],10)
    z6=attach(sample(6,731),False)
    assert not np.any(z6)
    for positive in (True,False):
        x=sample(8,921)
        D=attach(x,False,positive)
        src=attach(x,True)
        R,piv=echelon(np.column_stack((D,src)))
        print("septic positive",positive,"rank and augmented",len(echelon(D)[1]),len(piv),
              "reduced",[[signed(c) for c in row] for row in R],flush=True)
    x=sample(10,734)
    D=attach(x,False,True)
    src=attach(x,True,True)
    R,piv=echelon(np.column_stack((D,src)))
    print("nonic positive square types",[key for key,_ in orbit_groups(9,True)],flush=True)
    print("nonic rank and augmented",len(echelon(D)[1]),len(piv),
          "reduced",[[signed(c) for c in row] for row in R],flush=True)


if __name__=="__main__":
    run()

