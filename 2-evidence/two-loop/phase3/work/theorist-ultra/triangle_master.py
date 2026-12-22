"""Half-integer triple-K shape arithmetic for logarithmic scalar theta kernels."""
from fractions import Fraction as Q
from itertools import product
from math import factorial, prod


def rising(x,m):
    return prod(x+i for i in range(m))


def halfgamma(x):
    assert x.denominator==2
    if x>0:
        return rising(Q(1,2),int(x-Q(1,2)))
    return halfgamma(x+1)/x


def pieces(dim,indices,lengths):
    # Divide the position integral by the area of the coordinate unit sphere.
    # Large-radius normalization gives coefficient -1 of log(perimeter).
    d=Q(dim,2)
    assert sum(indices)==d
    N=[int(abs(v)-Q(1,2)) for v in indices]
    P=sum(lengths)
    log=Q(0)
    finite=Q(0)
    for js in product(*[range(n+1) for n in N]):
        coeff=prod(Q(factorial(n+j),factorial(j)*factorial(n-j)*2**j)*p**int(v-Q(1,2)-j)
                   for n,j,p,v in zip(N,js,lengths,indices))
        t=(dim-3)//2-sum(js)
        if t>0:
            finite+=coeff*factorial(t-1)/P**t
        else:
            m=-t
            pole=coeff*(-P)**m/factorial(m)
            log-=pole
            finite+=pole*sum(Q(1,i) for i in range(1,m+1))
    # gamma and pi prefactors, removing the common area and its Gaussian unit.
    norm=Q(2)**int(Q(3,2)-d)/prod(halfgamma(v) for v in indices)
    return norm*log,norm*finite


def main():
    ntests=0
    for dim in (3,5,7,9,11,13,15):
        for a in range(1,dim-1):
            for b in range(1,dim-a):
                c=dim-a-b
                exps=[Q(dim,2)-x for x in (a,b,c)]
                for sides in ((2,3,4),(3,4,5),(3,5,7)):
                    log,_=pieces(dim,exps,list(map(Q,sides)))
                    assert log==-1,(dim,exps,sides,log)
                    ntests+=1
    coeff=[Q(1),Q(3,7),Q(4,21),Q(2,35)]
    for sides in ((2,3,4),(3,4,5),(3,5,7),(5,2,3)):
        p=list(map(Q,sides))
        log,val=pieces(11,[Q(9,2),Q(1,2),Q(1,2)],p)
        assert val==sum(c*(p[0]/sum(p))**j for j,c in enumerate(coeff,1))
    print("verified scalar logarithms",ntests,"and independent (1,5,5) shape formula")


if __name__=="__main__":
    main()
