"""All heat weights at two physical graviton waves, checked by a local heat expansion."""
from collections import defaultdict
from fractions import Fraction as Q
from math import factorial, prod


def moment(a,b,u,v):
    if a!=b:
        return 0
    return Q(factorial(a),2**a)*prod(Q(2*i+1,2) for i in range(u))*prod(Q(2*i+1,2) for i in range(v))


def coefficients(highest):
    # p.k=1, S=2. x=ell.p, y=ell.k, u and v are the two squared fibre momenta.
    cur={(0,0,0,0,0,0):1}
    result=[Q(0)]*(highest+1)
    for n in range(2*highest+3):
        nxt=defaultdict(int)
        for (mask,t,a,b,u,v),value in cur.items():
            if mask==3 and t%2==0:
                result[t//2]+=Q(value,factorial(n))*moment(a,b,u,v)
            first,second=bool(mask&1),bool(mask&2)
            if t+1<=2*highest:
                if first:
                    nxt[mask,t+1,a+1,b,u,v]-=2*value
                if second:
                    nxt[mask,t+1,a,b+1,u,v]-=2*value
            if t+2<=2*highest and first and second:
                nxt[mask,t+2,a,b,u,v]-=2*value
            for bit in (1,2):
                if not mask&bit:
                    nxt[mask|bit,t,a,b,u+1,v]+=2*value
                    nxt[mask|bit,t,a,b,u,v+1]-=2*value
            if not mask:
                nxt[3,t,a+1,b+1,u,v]-=4*value
                nxt[3,t,a,b,u+1,v]-=4*value
                nxt[3,t,a,b,u,v+1]-=4*value
        cur={key:v for key,v in nxt.items() if v}
    assert not cur
    # Convert the coordinate heat kernel to the Riemannian volume kernel.
    result[0]+=2
    return result


def scalar_weight(m):
    return Q(4*m*(m-1)*factorial(m),factorial(2*m+2))


def main():
    direct=coefficients(8)
    assert direct==[(-2)**m*scalar_weight(m) for m in range(9)]
    assert scalar_weight(2)==Q(1,45)
    print("a10 / (-S)^5",scalar_weight(5),"a12 / S^6",scalar_weight(6))
    print("open F_yABC,F_muABC (stripped wave derivative) / (-S)^5",scalar_weight(5)/2)
    print("d_y F_ABCD,F_ABCD / S^6",2*scalar_weight(6))
    print("direct recurrence at S=2",direct)


if __name__=="__main__":
    main()
