"""Universal reduced normal derivative for every screened B10 numerator through
E=13. At most two insertions of the second normal axis occur. Check the
logarithmic differential kernel against angular averaging and Wishart moments."""
from fractions import Fraction as F
from math import factorial,comb
from time import perf_counter
import json
def harmonic(i):return sum((F(1,k) for k in range(1,i+1)),F())
def circle(i):return F(comb(2*i,i),4**i)
def independent(m,a,b,d):
    # a,b,d are the variances and covariance of two linear forms on the
    # two-loop routing space. First and second insertions are on perpendicular
    # axes of the strict normal plane, before angular averaging.
    x,y=a/2,b/2;dev=b-d*d/a;w=d*d/a
    f=[];g=[]
    for i in range(m+1):
        strict=circle(i)*2**i*a**i*factorial(i)/factorial(2*i)
        derivative=strict*harmonic(i)
        # <X^{2i}Y^2> = c_i/(2i+2) E[(2i+1)|A|^{2i}|B|²
        #                           -2i|A|^{2i-2}(A.B)²].
        g.append(derivative*y+strict*((2*i+1)*dev+w)/(2*(i+1)))
        f.append(derivative)
    return (sum((-x)**(m-j)*f[j]/factorial(m-j) for j in range(m+1)),
            sum((-x)**(m-j)*(g[j]-y*f[j])/factorial(m-j) for j in range(m+1)))
def proposed(m,a,b,d):
    x,y,z=a/2,b/2,d/2
    f=(-1)**(m+1)*x**m/(m*factorial(m)) if m else F()
    g=(-1)**m*(x**m*y-(2*(x*y-z*z)*x**(m-1) if m else 0))/factorial(m+1)
    return f,g
def main():
    st=perf_counter();tested=0;rows=[]
    for pars in ((2,3,0),(5,7,2),(3,13,-5),(5,20,10),(2,8,-4),(-2,3,1)):
        a,b,d=map(F,pars)
        for m in range(13):
            A=independent(m,a,b,d);B=proposed(m,a,b,d);assert A==B,(pars,m,A,B);tested+=2
            if pars==(5,7,2) and m in (0,1,2,6,11):rows.append([m,*map(str,A)])
    # Check derivative directly at integer normal dimensions by interpolating
    # exact circle averages of the Wishart radial laws. This avoids importing
    # any multivariate matrix hypergeometric implementation.
    def values(m,nu,a,b,d):
        R=F(1)
        for i in range(m):R*=nu+2*i
        base=circle(m)*a**m*R/factorial(2*m)
        return base,base*((b-d*d/a)*((2*m+1)*nu-2*m)+(d*d/a)*(nu+2*m))/(4*(m+1))
    for m in range(13):
        a,b,d=map(F,(5,7,2));raw=[]
        for j in range(m+2):
            z=F(2+2*j);raw.append(values(m,z,a,b,d))
        col=raw[:];dr=[F(),F()]
        for k in range(1,len(raw)):
            col=[tuple(y-x for y,x in zip(l,r)) for l,r in zip(col[1:],col)]
            for u in range(2):dr[u]+=(-1)**(k-1)*col[0][u]/k
        h=harmonic(m);v=raw[0][0];expect=[v*h,raw[0][1]*h+v*((2*m+1)*(b-d*d/a)+d*d/a)/(2*(m+1))]
        assert dr==expect;tested+=2
    print(json.dumps(dict(exact_checks=tested,sample_coefficients=rows,max_expanded_r=12,
       seconds=perf_counter()-st,formula='strict exp(Q) times sum_{r>=1} (-1)^{r+1}/r! [T^r/r - 2 det(M) T^{r-2}] modulo fourth degree in the second normal source; omit determinant at r=1. M is the two-by-two normal-axis source covariance divided by two. T=trace M.'),indent=2))
if __name__=='__main__':main()
