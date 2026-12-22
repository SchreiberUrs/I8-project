"""Exact finite-flavour tests of continuous compact momentum and the two-loop colour."""
from fractions import Fraction as F
from itertools import product
from math import prod


def inverse(matrix):
    n = len(matrix)
    rows = [[F(a) for a in row]+[F(i==j) for j in range(n)] for i,row in enumerate(matrix)]
    for j in range(n):
        pivot = next(k for k in range(j,n) if rows[k][j])
        rows[j], rows[pivot] = rows[pivot], rows[j]
        scale = rows[j][j]
        rows[j] = [a/scale for a in rows[j]]
        for k in range(n):
            if k != j:
                c = rows[k][j]
                rows[k] = [a-c*b for a,b in zip(rows[k],rows[j])]
    return [row[n:] for row in rows]


class TraceAlgebra:
    """Q times Q[x,y]/(x^(a+1),y^(b+1)), in the product monomial basis."""

    def __init__(self, a, b):
        self.a, self.b = a,b
        self.basis = [None]+list(product(range(a+1),range(b+1)))
        self.n = len(self.basis)
        self.pair = [[self.trace_word([i,j]) for j in range(self.n)] for i in range(self.n)]
        self.dual = inverse(self.pair)

    def trace_word(self, word):
        terms = [self.basis[i] for i in word]
        if all(x is None for x in terms):
            return F(2)
        if any(x is None for x in terms):
            return F(0)
        exponent = tuple(map(sum,zip(*terms)))
        if exponent == (0,0):
            return F(-3)
        if exponent == (self.a,self.b):
            return F(5)
        return F(0)

    def multiply(self, i, j):
        x,y = self.basis[i],self.basis[j]
        if x is None or y is None:
            return 0 if x is y is None else None
        result = (x[0]+y[0],x[1]+y[1])
        return self.basis.index(result) if result in self.basis else None

    def verify(self):
        n = self.n
        channels = [(i,k,self.dual[i][k]) for i in range(n) for k in range(n) if self.dual[i][k]]
        handle = [F(0)]*n
        for i,j,val in channels:
            ij = self.multiply(i,j)
            if ij is not None:
                handle[ij] += val
        assert handle[0] == F(1,2) and handle[-1] == F(n-1,5)
        assert all(c==0 for c in handle[1:-1])
        handle2 = [F(0)]*n
        for i,j in product(range(n),repeat=2):
            k = self.multiply(i,j)
            if k is not None:
                handle2[k] += handle[i]*handle[j]
        assert handle2 == [F(1,4)]+[F(0)]*(n-1)
        # D=b*x*d/dx-a*y*d/dy preserves the chosen trace and products.
        weight = [0]+[self.b*i-self.a*j for i,j in self.basis[1:]]
        for i,j in product(range(n),repeat=2):
            k = self.multiply(i,j)
            if k is not None:
                assert weight[k]==weight[i]+weight[j]
            assert (weight[i]+weight[j])*self.pair[i][j]==0
        # Contract the two trivalent nodes explicitly with inverse Gram matrices on all three edges.
        left = {(i,j,k):[self.trace_word([a,i,j,k]) for a in range(n)]
                for i,j,k in product(range(n),repeat=3)}
        theta = [[F(0)]*n for _ in range(n)]
        for p,q,r in product(channels,repeat=3):
            lhs,rhs = left[p[0],q[0],r[0]], left[p[1],q[1],r[1]]
            for i,x in enumerate(lhs):
                if x:
                    for j,y in enumerate(rhs):
                        if y:
                            theta[i][j] += p[2]*q[2]*r[2]*x*y
        for i,j in product(range(n),repeat=2):
            assert theta[i][j] == sum(c*self.trace_word([i,j,k]) for k,c in enumerate(handle2))
            assert theta[i][j]*weight[i] == 0
        x,y = self.basis.index((1,0)),self.basis.index((0,1))
        top = [x]*self.a+[y]*self.b
        assert self.trace_word(top)*weight[x]!=0
        return {"exponent_limits":[self.a,self.b],"dimension":n,"weights":weight,
                "Euler_basis_coefficients":list(map(str,handle)), "two_loop_coefficients":list(map(str,handle2)),
                "scalar_two_loop_control":str(theta[0][0]),"theta_external_entries_checked":n*n,
                "tree_trace_including_Dx":str(self.trace_word(top)*weight[x])}


def matmul(x,y):
    return [[sum(x[i][k]*y[k][j] for k in range(2)) for j in range(2)] for i in range(2)]


def jordan(x,y):
    a,b = matmul(x,y),matmul(y,x)
    return [[F(a[i][j]+b[i][j],2) for j in range(2)] for i in range(2)]


def matrix_current():
    a,b,c = [[0,1],[0,0]],[[0,1],[0,0]],[[0,0],[1,0]]
    # Witt generators d/dx, x d/dx, x^2 d/dx yield nested coefficients (2,-2,0).
    degrees = (0,1,2)
    coeff = []
    colors = []
    for i in range(3):
        m,n,p = degrees[i],degrees[(i+1)%3],degrees[(i+2)%3]
        coeff.append((n-m)*(p-m-n+1))
        vectors = (a,b,c)
        colors.append(jordan(jordan(vectors[i],vectors[(i+1)%3]),vectors[(i+2)%3]))
    assert coeff == [2,-2,0]
    jacobi = [[sum(k*t[i][j] for k,t in zip(coeff,colors)) for j in range(2)] for i in range(2)]
    assert jacobi == [[0,-1],[0,0]]
    return {"Witt_nested_coefficients":coeff,"Jacobiator_in_units_x_d_dx":[list(map(str,row)) for row in jacobi]}


def quadrature():
    # m*Sbar''(0)/pi^3 on the uniform q-point cover.
    values = {}
    for q in range(1,13):
        r = F(1,2**q)
        val = -8*q*q*r*(1+r)/(1-r)**3
        assert val < 0
        values[str(q)] = str(val)
    assert values["1"] == "-48" and values["2"]=="-640/27"
    return values


def certificate():
    return {"commutative_Frobenius":[TraceAlgebra(a,b).verify() for a,b in ((1,1),(2,1),(1,2),(2,2))],
            "matrix_flavour":matrix_current(),"finite_cover_hessians":quadrature()}

