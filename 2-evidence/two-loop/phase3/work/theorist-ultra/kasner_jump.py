"""Local heat coefficients on Ricci-flat Kasner and a physical CJS open jet pair."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, prod


def rising(x,n):
    return prod(x+i for i in range(n))


def binom(x,n):
    return prod(x-i for i in range(n))/Q(factorial(n))


def frame(groups):
    exps=tuple(p for p,m in groups)
    multiplicities=tuple(m for p,m in groups)
    assert sum(p*m for p,m in groups)==sum(p*p*m for p,m in groups)==1
    coeffs=[[binom(-2*p,j) for j in range(13)] for p in exps]
    return multiplicities,coeffs


def moment(powers,mults):
    return prod(rising(Q(m,2),n) for m,n in zip(mults,powers))


def up(ks,index):
    return tuple(k+(i==index) for i,k in enumerate(ks))


def transport(groups):
    # One-dimensional off-diagonal heat transport at fixed three spatial momenta,
    # followed by their Gaussian averages. W0=-epsilon^2/(4U^2) after conjugation.
    mults,coeffs=frame(groups)
    cur={(0,(0,)*len(mults)):Q(1)}
    result=[Q(0)]*7
    for n in range(19):
        nxt=defaultdict(Q)
        for (j,ks),val in cur.items():
            a=2*n+j-2*sum(ks)
            assert 0<=a<=12
            if j==0:
                assert a%2==0
                result[a//2]+=val*moment(ks,mults)
            if j>=2:
                nxt[j-2,ks]+=val*j*(j-1)
            for h in range(13-a):
                if a+h+2<=12:
                    nxt[j+h,ks]+=val*Q((-1)**h*(h+1),4)
                if h:
                    for idx,C in enumerate(coeffs):
                        if C[h]:
                            nxt[j+h,up(ks,idx)]-=val*C[h]
        # (n+1+x d_x) u_(n+1) = (d_x^2 - perturbing potential) u_n.
        cur={(j,ks):val/(n+1+j) for (j,ks),val in nxt.items() if val}
    assert not cur
    return result


def exponential(groups,max_degree=12):
    # Independent plane-wave conjugation in all four dimensions. x was rescaled
    # to sqrt(s)*X; h=epsilon*sqrt(s). q is the power of i*ell_X in the free drift.
    mults,coeffs=frame(groups)
    cur={(0,0,0,(0,)*len(mults)):Q(1)}
    result=[Q(0)]*(max_degree//2+1)
    for n in range(2*max_degree+1):
        nxt=defaultdict(Q)
        for (a,j,q,ks),val in cur.items():
            if j==0 and q%2==0 and a%2==0:
                result[a//2]+=val*(-1)**(q//2)*rising(Q(1,2),q//2)*moment(ks,mults)/factorial(n)
            if j:
                nxt[a,j-1,q+1,ks]+=2*j*val
            if j>=2:
                nxt[a,j-2,q,ks]+=j*(j-1)*val
            for h in range(max_degree+1-a):
                if a+h+2<=max_degree:
                    nxt[a+h+2,j+h,q,ks]+=val*Q((-1)**h*(h+1),4)
                if h:
                    for idx,C in enumerate(coeffs):
                        if C[h]:
                            nxt[a+h,j+h,q,up(ks,idx)]-=val*C[h]
        cur={k:v for k,v in nxt.items() if v}
    assert not cur
    return result


def main():
    kasner=((Q(-1,3),1),(Q(2,3),2))
    flat=((Q(1),1),(Q(0),2))
    assert transport(flat)==[1,0,0,0,0,0,0]
    a=transport(kasner)
    assert a[:3]==[1,0,Q(16,1215)] and a[-1]
    print("Kasner a0..a12",a,flush=True)
    assert exponential(kasner)==a
    print("physical open pair c/epsilon^12",2*a[-1],flush=True)


if __name__=="__main__":
    main()
