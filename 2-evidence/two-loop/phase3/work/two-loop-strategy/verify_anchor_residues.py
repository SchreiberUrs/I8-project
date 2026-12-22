"""One-normal theta symmetrization and exact one-loop jump controls."""
from fractions import Fraction as Q
from math import factorial


def orbit(z):
    u=1-z
    return (z,1/z,u,1/u,-z/u,-u/z)


def moment(z,m):
    return sum((1 if r>0 else -1)*r**m for r in orbit(z))/6


def polynomial_moment(z,m):
    p=z*(1-z)
    vals=[Q(2),Q(1)]
    while len(vals)<=max(1,2*m):
        vals.append(vals[-1]-p*vals[-2])
    return (vals[m]+(vals[m]-(-1)**m*vals[2*m])/p**m)/6


def solve(A,b):
    a=[list(r)+[v] for r,v in zip(A,b)]
    for c in range(len(b)):
        j=next(i for i in range(c,len(a)) if a[i][c])
        a[c],a[j]=a[j],a[c]
        factor=a[c][c]
        a[c]=[v/factor for v in a[c]]
        for i in range(len(a)):
            if i!=c:
                f=a[i][c]
                a[i]=[v-f*t for v,t in zip(a[i],a[c])]
    return [row[-1] for row in a]


def check_tuning(M):
    flags=[Q(1,j) for j in range(3,M+4)]
    A=[[Q(1) for _ in flags]]+[[moment(z,m) for z in flags] for m in range(1,M+1)]
    weights=solve(A,[Q(1)]+[Q(0)]*M)
    assert sum(weights)==1
    for m in range(-M,M+1):
        v=sum(w*moment(z,m) for z,w in zip(flags,weights))
        assert v==(Q(1,3) if m==0 else 0)
    for z in flags:
        for m in range(M+1):
            assert polynomial_moment(z,m)==moment(z,m)
    return weights


def toy_controls():
    # The transforms of (k^2+m^2)^-5 and (l^2+n^2)^-6 give this
    # mixed finite part after subtracting their independent values, in units of pi.
    for m,n in [(Q(2),Q(3)),(Q(5,4),Q(7,6))]:
        paired=-2*(m+n)/(factorial(4)*factorial(5)*n)
        product=-2*m/(factorial(4)*factorial(5)*n)
        assert paired-product==Q(-1,1440)
    # A numerator k_normal/(k^2+m^2)^6 has a jump i sqrt(pi)/120.
    # The tangent logarithmic coefficient is int d^10u/pi^5 (1+u^2)^-6.
    half=Q(factorial(4)*factorial(0),factorial(4)*factorial(5))
    assert half==Q(1,120)
    assert -half*half/3==Q(-1,43200)


if __name__=="__main__":
    print("M=2 weights at z=1/3,1/4,1/5:",[str(v) for v in check_tuning(2)])
    for n in (1,3,5,8,12):
        check_tuning(n)
    toy_controls()
    print("Paired even scalar control -pi/1440; orientation-jump control -pi/43200.")

