"""A regular nine-wave physical product can be blind to every contact below weight twenty.

Evaluate A19's Bose-symmetric oriented nine-strength density at two finite primes.
The momenta and polarization frames themselves are constructed over the rationals.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations,permutations
from pathlib import Path
from random import Random
import argparse
import hashlib
import json
import numpy as np
from B15_soft_trade import nvec,plus,scale,dot,regular

ROOT=Path(__file__).resolve().parent
G=(4,5,6,7,0,1,2,3,8,9,10)
MASKS={d:[sum(1<<j for j in I) for I in combinations(range(11),d)] for d in range(12)}
FULL=(1<<11)-1


@lru_cache(None)
def ox(i,j):
    return (-1)**sum((j&((1<<t)-1)).bit_count() for t in range(11) if i>>t&1)


def wedge(a,b,p):
    r={}
    for i,u in a.items():
        for j,v in b.items():
            if i&j:continue
            m=i|j;r[m]=(r.get(m,0)+ox(i,j)*u*v)%p
    return {m:v for m,v in r.items() if v}


def inside(v,T,p):
    w={}
    for m,a in T.items():
        for i,b in enumerate(v):
            if b and m>>G[i]&1:
                j=G[i];k=m^(1<<j)
                w[k]=(w.get(k,0)+(-1)**((m&((1<<j)-1)).bit_count())*a*b)%p
    return {m:v for m,v in w.items() if v}


def lowered(m):
    seq=[G[j] for j in range(11) if m>>j&1]
    return sum(1<<j for j in seq),(-1)**sum(a>b for i,a in enumerate(seq) for b in seq[i+1:])


def gram(t,d,p):
    rows=t.reshape((-1,len(MASKS[d])))
    mirror=[lowered(m) for m in MASKS[d]]
    b=rows[:,[MASKS[d].index(m) for m,_ in mirror]]*np.asarray([s for _,s in mirror])
    return (rows@b.T)%p


def fixture(trial):
    rng=Random(913003+trial)
    while True:
        P=[nvec(rng) for _ in range(7)];q=nvec(rng);K=scale(-1,plus(*P))
        if not dot(K,q):continue
        v=scale(dot(K,K)/(2*dot(K,q)),q);P.extend([v,plus(K,scale(-1,v))])
        if regular(P) and all(any(k[:4]) and any(k[4:]) for k in P):break
    def screen(c):
        j=next(i for i,x in enumerate(c) if x)
        y=[Q(rng.randrange(-12,13)) for _ in range(4)]
        y[j]=-sum(y[i]*c[i] for i in range(4) if i!=j)/c[j]
        return y
    def axis(pos):
        return [Q(int(j==pos)) for j in range(11)]
    pol=[]
    for i,k in enumerate(P):
        pl=lambda:screen(k[4:])+[Q(0)]*7
        mi=lambda:[Q(0)]*4+screen(k[:4])+[Q(0)]*3
        if i==0:f=[pl(),mi(),axis(8)]
        elif i<=4:f=[pl(),pl(),axis((9,10,10,10)[i-1])]
        else:f=[pl(),pl(),pl()]
        assert all(not sum(x[j]*(list(k)+[0]*3)[G[j]] for j in range(11)) for x in f)
        pol.append(f)
    return P,pol


def oriented(P,frames,p,full=False):
    red=lambda x:int(x.numerator)*pow(int(x.denominator),-1,p)%p
    vec=lambda a:{1<<j:red(x) for j,x in enumerate(a) if x}
    mom=[[red(v) for v in ((Q(0),)*4+k[4:]+(Q(0),)*3 if not full else k+(Q(0),)*3)] for k in P]
    F=[]
    for k,frame in zip(mom,frames):
        z={1<<i:x for i,x in enumerate(k) if x}
        for v in frame:z=wedge(z,vec(v),p)
        F.append(z)
    singled=[[inside(k,f,p) for k in mom] for f in F]
    double=[[[inside(l,s,p) for l in mom] for s in row] for row in singled]
    array=lambda v,d:[v.get(m,0) for m in MASKS[d]]
    sg=np.asarray([[array(q,3) for q in row] for row in singled],dtype=np.int64)
    dg=np.asarray([[[array(q,2) for q in col] for col in row] for row in double],dtype=np.int64)
    S=gram(sg,3,p).reshape((9,9,9,9))
    D=gram(dg,2,p).reshape((9,9,9,9,9,9))
    eps=np.zeros((9,9,9),dtype=np.int64)
    for i,f in enumerate(F):
        for j,g in enumerate(F):
            if i==j:continue
            w=wedge(f,g,p)
            for b in range(9):
                if b in (i,j):continue
                y=singled[b][i]
                eps[i,j,b]=sum(v*y.get(FULL^m,0)*ox(m,FULL^m) for m,v in w.items())%p
    # X,A,B,C,D,Y,E,F,G are the exact nine strength roles in A19 NOTE 7.
    n=0;s=0
    seq=iter(permutations(range(9)))
    from itertools import islice
    while group:=list(islice(seq,8192)):
        x,a,b,c,d,y,e,f,g=np.asarray(group,dtype=np.int64).T
        u=eps[x,a,b]*D[c,x,g,d,x,f]%p
        u=u*S[y,d,e,x]%p
        u=u*D[f,y,a,g,y,d]%p
        n+=int(np.count_nonzero(u));s+=int(np.sum(u))
    return int(s%p),n


def certificate():
    for trial in range(30):
        P,frames=fixture(trial)
        try:value,live=oriented(P,frames,1009)
        except ValueError:continue
        if not value:continue
        cases=[]
        for p in (1009,65537):
            a,n=oriented(P,frames,p)
            b,m=oriented(P,frames,p,True)
            assert a==b and n==m and a
            cases.append({'prime':p,'value_on_full_regular_momenta':a,'value_on_highest_weight_projection':b,'nonzero_Bose_terms':n})
        total=sum(dot(x,y)**2 for x,y in combinations(P,2))
        assert total>0
        ser=lambda z:[ser(x) for x in z] if isinstance(z,(list,tuple)) else str(z)
        source=json.dumps(ser((P,frames)),separators=(',',':')).encode()
        return {'rational_trial':trial,'kinematics_and_frame_sha256':hashlib.sha256(source).hexdigest(),
            'physical_external_weights':[0,2,2,2,2,3,3,3,3],'total_boost_weight':20,
            'pair_square_sum':str(total),'regular_proper_splits':2**8-9-1,'Bose_terms':362880,'primes':cases}
    raise RuntimeError('no nonzero generic trial')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');a=p.parse_args()
    z=certificate();path=ROOT/'B15-extremal-physical.json'
    if a.verify:assert json.loads(path.read_bytes())==z
    else:path.write_bytes((json.dumps(z,sort_keys=True,indent=2)+'\n').encode())
    print(z,flush=True)

