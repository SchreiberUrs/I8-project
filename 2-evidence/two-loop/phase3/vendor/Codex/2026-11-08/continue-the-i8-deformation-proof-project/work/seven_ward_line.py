"""A simultaneous supersymmetric momentum line for all 56 genuine six-plane poles."""
from itertools import combinations,permutations
from fractions import Fraction as Q
from math import prod
import random,json,numpy as np
import seven_simple_outer_checks as O
X=O.X;D=X.D;T=D.T;M=D.M;P=D.P;J=T.little(7)
cuts=list(combinations(range(7),2))+list(combinations(range(7),3))

def make(p,m,seed):
    s=np.array([Q(1),0,0,0],dtype=object);t=np.array([0,0,0,Q(1)],dtype=object)
    w=np.array([D.pp(p,i)@t for i in range(7)],dtype=object)
    anti=np.array([D.pp(m,i)@s for i in range(7)],dtype=object)
    rng=random.Random(seed);alpha=np.array([Q(0)]*7,dtype=object)
    det=lambda i,j:w[i,1]*w[j,2]-w[i,2]*w[j,1]
    for i,j,k in combinations(range(7),3):
        a=rng.randint(-5,5);alpha[i]+=a*det(j,k);alpha[j]+=a*det(k,i);alpha[k]+=a*det(i,j)
    # The pivot is invariant along the line, allowing a small normalization on this chart.
    alpha=alpha/alpha[0]
    c,d=(alpha@w)[0],(alpha@anti)[3]
    assert c and d and np.array_equal(alpha@w,c*s) and np.array_equal(alpha@anti,d*t)
    v=(t@p)*np.repeat(alpha,2);u=(s@m)*np.repeat(alpha,2)
    gp=np.outer(J@v,v)/c;gm=-np.outer(J@u,u)/d
    for k in (gp,gm):
        assert not np.any(k@k) and not np.any(k@J+J@k.T) and not np.any(k@J@k.T)
    assert np.array_equal(p@gp,np.outer(s,v)) and np.array_equal(m@gm,-np.outer(t,u))
    return gp,gm,alpha,c,d

def body(p,m,rows,cut,r):
    i,j=cut;ordinary=[i,j]+[v for v in range(7) if v not in cut]
    idx=[2*h+s for h in ordinary for s in (0,1)]
    p,m=p[:,idx],m[:,idx];rows=[z[idx] for z in rows]
    K={(0,0):D.mat(p,m,0,0,D.pp(m,1),r),(1,1):-D.mat(p,m,1,1,D.pp(m,0),r),(0,1):-D.cross(p,m,0,1),(1,0):D.cross(p,m,1,0)}
    product=1
    for z,w in zip(rows[:2],rows[2:]):
        product*=sum((1 if i==j else -1)*(z[2*i:2*i+2]@v@w[2*j:2*j+2]) for (i,j),v in K.items())
    mats=[D.pp(p,0)+D.pp(p,1)]+[D.pp(p,k) for k in range(2,7)]
    def pf(v):return v[0,1]*v[2,3]-v[0,2]*v[1,3]+v[0,3]*v[1,2]
    mass={(i,j):pf(x+y) for i,x in enumerate(mats) for j,y in enumerate(mats)}
    scalar=sum(v*sum(prod(mass[h[a],h[b]] for a,b in pattern) for h in permutations(range(6))) for v,pattern in X.polynomial())
    return -product*scalar

def line_fixture():
    p0,m0,*_=T.fixture();rng=random.Random(829)
    emb=np.eye(4,dtype=object)
    for i,j in [(0,1),(2,3),(1,2),(3,0),(2,0),(1,3),(0,2),(3,1)]:
        emb[i]+=rng.choice([1,-2,3])*emb[j]
    p0,m0=emb@p0,P.reverse(emb).T@m0
    for seed in range(81,115):
        gp,gm,a,c,d=make(p0,m0,seed)
        p=p0+p0@gp;m=m0+m0@gm
        m0s=[D.mass(p,t) for t in cuts];sl=[D.mass(p+p@gp,t)-x for t,x in zip(cuts,m0s)]
        if all(sl) and all(m0s) and len(set(-x/y for x,y in zip(m0s,sl)))==56:break
    else:raise ArithmeticError('no generic line')
    assert np.array_equal(make(p,m,seed)[0],gp) and np.array_equal(make(p,m,seed)[1],gm)
    for i in range(7):assert np.array_equal(M.anti(*T.block(p,i).T),D.pp(m,i))
    assert [D.mass(p-3*p@gp,t) for t in cuts]==[x-3*y for x,y in zip(m0s,sl)]
    return p,m,gp,gm,a,c,d,seed,m0s,sl,rng

def run():
    p,m,gp,gm,a,c,d,seed,m0s,sl,rng=line_fixture()
    rows=[M.tests(B,rng,1)[0] for B in (p,p,m,m)]
    values=[]
    for C,x,y in zip(cuts,m0s,sl):
        z=-x/y
        if len(C)==3:values.append(Q(0));continue
        l,t=p+z*p@gp,m+z*m@gm;assert not D.mass(l,C)
        rr=[row+z*row@k for row,k in zip(rows,(gp,gp,gm,gm))]
        value=body(l,t,rr,C,D.ref(346));assert value
        if len(values) in (0,10):
            val=body(l,t,rr,C,D.ref(622));assert val==value
            for k,B in enumerate((l,l,t,t)):rr[k]+=B[k]*Q(7,3)
            assert body(l,t,rr,C,D.ref(346))==value
        values.append(value)
    # F(z) in the transported detector frame. The polynomial part along the line is set to zero.
    reads=[sum(v/(x+q*y) for v,x,y in zip(values,m0s,sl)) for q in (0,2,4)]
    out=dict(seed=seed,alpha=list(map(str,a)),scales=list(map(str,(c,d))),channels=cuts,masses=list(map(str,m0s)),slopes=list(map(str,sl)),extreme_residues=list(map(str,values)),extreme_partial_fraction_reads=list(map(str,reads)))
    (P.root/'seven-ward-line.json').write_text(json.dumps(out,separators=(',',':')))
    print('distinct affine mass roots',len(set(-x/y for x,y in zip(m0s,sl))),'nonzero extreme residues',sum(bool(v) for v in values),flush=True)
if __name__=='__main__':run()
