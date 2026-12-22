"""Truncated power series in eps with exact Fraction coefficients (order M), usable as a field element in the
IBP and moment code (all denominators that occur have nonzero constant terms)."""
from fractions import Fraction as Fr
M = 4
class S:
    __slots__ = ('c',)
    def __init__(self, c):
        c = [Fr(x) for x in c][:M]; self.c = tuple(c + [Fr(0)]*(M - len(c)))
    @staticmethod
    def lift(x): return x if isinstance(x, S) else S([x])
    def __add__(self, o): o = S.lift(o); return S([a + b for a, b in zip(self.c, o.c)])
    __radd__ = __add__
    def __neg__(self): return S([-a for a in self.c])
    def __sub__(self, o): return self + (-S.lift(o))
    def __rsub__(self, o): return S.lift(o) - self
    def __mul__(self, o):
        o = S.lift(o); out = [Fr(0)]*M
        for i, a in enumerate(self.c):
            if a:
                for j in range(M - i): out[i + j] += a*o.c[j]
        return S(out)
    __rmul__ = __mul__
    def inv(self):
        a0 = self.c[0]
        if a0 == 0: raise ZeroDivisionError('series without constant term')
        out = [Fr(0)]*M; out[0] = 1/a0
        for n in range(1, M):
            out[n] = -sum(self.c[k]*out[n - k] for k in range(1, n + 1))/a0
        return S(out)
    def __truediv__(self, o):
        o = S.lift(o)
        return self*o.inv()
    def __rtruediv__(self, o): return S.lift(o)*self.inv()
    def __pow__(self, n):
        out = S([1])
        for _ in range(n): out = out*self
        return out
    def __bool__(self): return any(self.c)
    def __eq__(self, o): return self.c == S.lift(o).c
    def __hash__(self): return hash(self.c)
    def __repr__(self): return 'S(' + ', '.join(str(x) for x in self.c) + ')'
def gauss_solve(A, b):
    """solve A x = b over a field (Fraction or S); A list of rows; pivots chosen with nonzero leading term"""
    n = len(A); A = [list(r) + [b[i]] for i, r in enumerate(A)]
    def lead(x): return x.c[0] if isinstance(x, S) else x
    for col in range(n):
        piv = next(r for r in range(col, n) if lead(A[r][col]) != 0)
        A[col], A[piv] = A[piv], A[col]
        inv = 1/A[col][col]
        A[col] = [x*inv for x in A[col]]
        for r in range(n):
            if r != col and A[r][col]:
                f = A[r][col]; A[r] = [x - f*y for x, y in zip(A[r], A[col])]
    return [A[i][n] for i in range(n)]
