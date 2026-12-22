"""Rational noncollinear real phases project out complete short-branch moment families."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement


def direction(x):
    return (1-x*x)/(1+x*x),2*x/(1+x*x)


def sides(a,b):
    ca,sa=direction(a)
    cb,sb=direction(b)
    sn=sa*cb+ca*sb
    return (Q(1),sa/sn,sb/sn)


def cheb(l,x):
    a,b=1,x
    for _ in range(l):
        a,b=b,2*x*b-a
    return a


def orbit(s,m,l):
    value=0
    for i,c in enumerate(s):
        a,b=s[(i+1)%3],s[(i+2)%3]
        cosine=(a*a+b*b-c*c)/(2*a*b)
        value+=((a/b)**m+(b/a)**m)*cheb(l,cosine)
    return value/6


def weights(columns):
    # Solve all moments and force normalization using rational elimination.
    rows=[list(x)+[Q(j==0)] for j,x in enumerate(zip(*columns))]
    pivots=[]
    for j in range(len(columns)):
        i=len(pivots)
        if i==len(rows):
            break
        a=next((r for r in range(i,len(rows)) if rows[r][j]),None)
        if a is None:
            continue
        rows[a],rows[i]=rows[i],rows[a]
        v=rows[i][j]
        rows[i]=[x/v for x in rows[i]]
        for h in range(len(rows)):
            if h!=i:
                v=rows[h][j]
                rows[h]=[x-v*y for x,y in zip(rows[h],rows[i])]
        pivots.append(j)
    assert all(not row[-1] for row in rows[len(pivots):])
    w=[Q(0)]*len(columns)
    for i,j in enumerate(pivots):
        w[j]=rows[i][-1]
    return w,len(pivots)


def main():
    angles=[Q(1,2),Q(1,3),Q(2,3),Q(1,4),Q(3,4),Q(2,5),Q(3,5)]
    triangles=[sides(a,b) for a,b in combinations_with_replacement(angles,2)]
    ms=[(m,l) for m in range(3) for l in range(6) if (m+l)%2]
    columns=[[Q(1)]+[orbit(s,m,l) for m,l in ms] for s in triangles]
    w,r=weights(columns)
    assert sum(w)==1 and all(sum(c*col[j] for c,col in zip(w,columns))==0 for j in range(1,len(ms)+1))
    # A tiny independent example for the degree-zero rank-one angular term.
    a,b=(Q(3),Q(4),Q(5)),(Q(5),Q(12),Q(13))
    x,y=orbit(a,0,1),orbit(b,0,1)
    w1=-y/(x-y)
    assert w1*x+(1-w1)*y==0
    print("two right triangles, moments and weights",x,y,w1,1-w1)
    print("tested power/angular pairs",ms,"rank including constant",r,"nonzero weights",sum(bool(c) for c in w))


if __name__=="__main__":
    main()
