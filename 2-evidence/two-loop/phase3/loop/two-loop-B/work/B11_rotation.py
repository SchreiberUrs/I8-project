"""Integer Fourier intertwining check in the B5 exterior-mask convention."""
from collections import defaultdict
from functools import cache
from itertools import combinations,product
from pathlib import Path
from hashlib import sha256
import json
W=Path(__file__).resolve().parent
def sgn(a,b):
    return -1 if sum((b&((1<<j)-1)).bit_count() for j in range(a.bit_length()) if a>>j&1)%2 else 1
def pair(r):
    h,s=divmod(r,2)
    return 1<<(4*h+2*s),1<<(4*((h+3)%6)+2*s+1),1 if h<3 else -1
VAC=sum(1<<(4*h+s) for h in range(6) for s in (1,3))
def number(m):
    return (m&63).bit_count()-(m>>6).bit_count()
@cache
def coefficients(target):
    # Pull one output monomial back into the two chiral algebras. Strip the
    # common i^|R| and power of sqrt(2) for each fixed chiral input.
    choices=[]
    for r in range(12):
        a,b,h=pair(r)
        both=(bool(target&a),bool(target&b))
        choices.append(((0,0),) if both==(False,True) else ((1,1),) if both==(True,False) else ((1,0),(0,1)))
    out={}
    for occupations in product(*choices):
        L=sum(o[0]<<r for r,o in enumerate(occupations))
        R=sum(o[1]<<r for r,o in enumerate(occupations))
        m=VAC;c=sgn(L,R)
        for r in range(11,-1,-1):
            l,y=occupations[r]
            if not(l or y):continue
            a,b,h=pair(r)
            if not target&b:
                m^=b;c*=sgn(b,m)*h*(-1 if y else 1)
            if target&a:
                c*=sgn(a,m);m|=a
            if l and y:c*=2
        assert m==target
        out[L,R]=c
    return out
def neighbours(m):
    # Direct original wedge Q01 + contraction Q23 + wedge Q23 + contraction Q01.
    for h in range(3):
        for j in (0,2):
            for s,t,sign in ((0,1,1),(1,0,-1)):
                a=1<<(4*h+s+j);b=1<<(4*(h+3)+t+j)
                if not(m&a or m&b):yield m|a|b,sign*sgn(b,m)*sgn(a,m|b)
                if m&a and m&b:yield m^a^b,sign*sgn(a,m^a)*sgn(b,m^a^b)
def check(m):
    out=defaultdict(int)
    for n,z in neighbours(m):
        for k,v in coefficients(n).items():out[k]+=z*v
    expected={k:(number(k[0])-number(k[1]))*v for k,v in coefficients(m).items()}
    keys=set(out)|set(expected)
    assert all(out[k]==expected.get(k,0) for k in keys)
    return len(keys),sum(bool(out[k]) for k in keys)
def main():
    # All four one-mode chiral states in the ordered basis 1,A,B,AB.
    small=[]
    for h in (1,-1):
        cols=((0,0,1,0),(h,0,0,1),(-h,0,0,1),(0,-2*h,0,0))
        for v,e in zip(cols,(0,h,-h,0)):
            assert (v[3],0,0,v[0])==tuple(e*x for x in v)
        small.append(dict(eta=h,columns=cols,eigenvalues=[0,h,-h,0]))
    tests=[]
    for k in (0,1,2):
        ws=(k+3,k+3,k,k)
        groups=[list(combinations(range(6),v)) for v in ws]
        for j in (0,1,7,23,51,97,113,196):
            m=sum(1<<(4*a+s) for s,g in enumerate(groups) for a in g[(j*(s+1)+3*s)%len(g)])
            tests.append([m,*check(m)])
    src=(Path(__file__),W/'B5_fourspan_extreme.py',W.parents[2]/'work/two-loop/chi9-seven/REBUILD-ANGULAR-COUPLINGS.py')
    dst=W/'B11-rotation.json'
    dst.write_text(json.dumps(dict(one_pair=small,integer_pullback_tests=tests,
             inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print('intertwiner',len(tests),sum(r[1] for r in tests),sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()

