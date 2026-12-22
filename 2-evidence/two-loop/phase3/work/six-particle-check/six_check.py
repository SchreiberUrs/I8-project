"""Exact six-particle kinematics, cubic moments, pole and normalization checks."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations
from math import factorial, prod
from collections import Counter
import json

LAM = ((3, 0), (0, 3), (3, 9), (-1, -8), (-4, -5), (-1, 1))
SIGN = (1, 1, 1, -1, -1, -1)
TIL = tuple(tuple(t * a for a in x) for t, x in zip(SIGN, LAM))
def det(a, b):
    return a[0]*b[1]-a[1]*b[0]

def matrix(l, r):
    assert all(sum(a[i]*b[j] for a,b in zip(l,r)) == 0 for i in range(2) for j in range(2))
    return tuple(tuple(det(a,b)*det(r[i],r[j]) for j,b in enumerate(l)) for i,a in enumerate(l))

def mass(s, labels):
    return sum(s[i][j] for i,j in combinations(labels,2))

def matchings(labels):
    if not labels:
        yield ()
        return
    a,*tail = labels
    for n,b in enumerate(tail):
        for rest in matchings(tail[:n]+tail[n+1:]):
            yield ((a,b),)+rest

def cubics(s):
    legs = list(range(len(s)))
    pair = sum(mass(s,I)**3 for I in combinations(legs,2))
    triple = sum(mass(s,I)**3 for I in combinations(legs,3))
    haf = sum(prod(s[i][j] for i,j in m) for m in matchings(legs))
    o1,o2 = F(10*pair+3*triple,32), 2*pair-triple
    assert o2 == 6*haf
    return o1,o2,haf

def cycles(size):
    for tail in permutations(range(1,size)):
        if tail[0] < tail[-1]:
            yield (0,)+tail

def simplex_cube(s):
    """Unoriented cyclic diagrams. Integrate X^3 by labelled Dirichlet moments."""
    n = len(s)
    ans = 0
    for cyc in cycles(n):
        terms = [(a,b,mass(s,cyc[a:b])) for a,b in combinations(range(n),2)
                 if mass(s,cyc[a:b])]
        for ijk in combinations_with_replacement(range(len(terms)),3):
            powers = Counter(x for j in ijk for x in terms[j][:2])
            multinomial = 6 // prod(factorial(v) for v in Counter(ijk).values())
            ans += multinomial*prod(terms[j][2] for j in ijk)*prod(factorial(v) for v in powers.values())
    return F(ans,factorial(n+5))

def normalized_box(s,t):
    u = -s-t
    mat = ((0,s,t,u),(s,0,u,t),(t,u,0,s),(u,t,s,0))
    moment = simplex_cube(mat)
    assert moment == F(s*t*u,2016)
    return mat

def padded(mat, n):
    m = len(mat)
    return tuple(tuple(mat[i][j] if i<m and j<m else 0 for j in range(n)) for i in range(n))

def lorentz(l, A):
    return tuple(tuple(sum(u*v for u,v in zip(row,p)) for row in A) for p in l)

def run():
    s=matrix(LAM,TIL)
    idx = tuple(range(6))
    two = {''.join(str(i+1) for i in k):mass(s,k) for k in combinations(idx,2)}
    three = {''.join(str(i+1) for i in k):mass(s,k) for k in combinations(idx,3) if k[0]==0}
    assert all(two.values()) and all(three.values())
    for k in combinations(idx,3):
        assert mass(s,k) == mass(s,sorted(set(idx)-set(k)))
    left=det(LAM[0],LAM[1])
    right=det(TIL[2],TIL[3])
    h=left**4*right**4
    o1,o2,haf=cubics(s)
    assert (left,right,haf)==(9,15,-47781576)
    assert matrix(lorentz(LAM,((2,1),(1,1))),lorentz(TIL,((1,-3),(2,-5))))==s
    # Physical residues: at four points each flavour occurs exactly twice.
    # At five each occurs two or three times. At three all flavours share one degree.
    for side in (2,3):
        for I in combinations(idx,side):
            for inner in range(256):
                external = (255,255,0,0,15,15)
                def counts(labels, crossing):
                    return [sum((external[i]>>j)&1 for i in labels)+((crossing>>j)&1) for j in range(8)]
                a=counts(I,inner)
                b=counts(set(idx)-set(I),255^inner)
                if side==2:
                    assert not ((a==[1]*8 or a==[2]*8) and all(t in (2,3) for t in b))
                else:
                    assert not (a==b==[2]*8)
    b4=normalized_box(2,3)
    assert simplex_cube(padded(b4,6))==simplex_cube(b4)
    m6=simplex_cube(s)
    # Independent reconstruction in the two-dimensional space of symmetric cubics.
    # Both O1 and stu reduce to 3 stu and stu respectively at four points.
    c1=F(1,6048)
    c2=(m6-c1*o1)/o2
    # Another independent conserved point from a Householder reflection.
    a=((1,2),(3,-1),(2,5))
    sums=tuple(map(sum,zip(*a)))
    ls=tuple((3*x,3*y) for x,y in a)+tuple((3*x-2*sums[0],3*y-2*sums[1]) for x,y in a)
    rs=tuple(tuple(sg*x for x in v) for sg,v in zip(SIGN,ls))
    q=matrix(ls,rs)
    f1,f2,_=cubics(q)
    assert simplex_cube(q)==c1*f1+c2*f2
    # Expansion of (3.30), acting on y^x by (x-2)/2.
    source={3:(F(2),F(4)),1:(F(4,3),F(16,3)),-1:(F(-8,5),F(-16,3)),-3:(F(-4,9),F(0))}
    raw={x:2*(a-b/2)/(x-2) for x,(a,b) in source.items()}
    d2=raw[-1]/raw[1]/36
    d3=raw[-3]/raw[1]/945
    assert d3/d2==F(-1,105)
    # 2 zeta(4) Gamma(2)/3!, Gaussian normalization and box polynomial.
    box3=F(1,16)*F(2,90*6)*F(1,2016)
    assert box3==F(1,8709120)
    return dict(angle12=left,square34=right,two=two,three=three,hafnian=haf,helicity=h,
                GW_O1=str(o1),GW_O2=o2,unit_soft_null=h*o2,hexagon_cube=str(m6),
                hexagon_in_GW_basis=[str(c1),str(c2)],d2_over_pi4=str(d2),d3_over_pi6=str(d3),
                classical_quartic_over_pi4=str(F(3,10)*F(1,96)**2),KK_quartic_over_pi6=str(box3),
                KK_six_over_pi6=str(h*12*2016*box3*m6))
if __name__ == "__main__":
    print(json.dumps(run(),indent=2))
