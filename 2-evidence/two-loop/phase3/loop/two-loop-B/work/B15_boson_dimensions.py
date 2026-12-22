"""Integer Weyl dimensions of physical ambient R^h F^(n-h) contacts at twenty derivatives.

Spin(11), full conserved shell, separate Bose statistics, finite weight. No modular-rank or
CRT interpretation of dimensions is used. A cyclic group algebra with support < N is exact.
"""
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, prod
from pathlib import Path
from time import process_time
import argparse
import json
import sys

ROOT=Path(__file__).resolve().parent
LOCAL=ROOT.parents[2]/'work'/'order2-explicit'/'runtime-local'
if LOCAL.is_dir():sys.path.insert(0,str(LOCAL))
try:
    from flint import fmpz as Integer
except ImportError:
    Integer=int
N=31
CAP=20
MAXN=9
BITS=224
BASE=1<<BITS
WIDTH=N*BITS
MASK=Integer((1<<WIDTH)-1)
ONE=[1]+[0]*(N-1);ZERO=[0]*N


def pack(r):
    return Integer(sum(int(x)<<(i*BITS) for i,x in enumerate(r)))


def fold(v):
    a=(v&MASK)+(v>>WIDTH)
    a=(a&MASK)+(a>>WIDTH)
    return a-MASK if a>=MASK else a+MASK if a<0 else a


def unpack(v):
    v=int(v)
    return [(v>>(i*BITS))&(BASE-1) for i in range(N)]


def mul(a,b):
    return unpack(fold(pack(a)*pack(b)))


def add(*terms):
    a=[sum(k*r[j] for k,r in terms) for j in range(N)]
    assert min(a)>=0
    return a


def shift(v,x):
    x%=N
    return v[-x:]+v[:-x] if x else v.copy()


def wedge(weights,k):
    v=ZERO.copy()
    for w in combinations(weights,k):v[sum(w)%N]+=1
    return v


def sym(weights,cap):
    r=[ONE.copy()]+[ZERO.copy() for _ in range(cap)]
    for x in weights:
        for i in range(1,cap+1):
            r[i]=[a+b for a,b in zip(r[i],shift(r[i-1],x))]
    return r


def adams(v,k):
    inv=pow(k,-1,N)
    return pack([v[(i*inv)%N] for i in range(N)])


def parts(point):
    T=[0]+[y for x in point for y in (x,-x)]
    V=wedge(T,1);T2=wedge(T,2);T3=wedge(T,3)
    B=add((1,mul(V,V)),(-1,T2))
    h=sym(T,CAP+3)
    hd=lambda n:h[n] if n>=0 else ZERO
    R=[];F=[]
    for d in range(CAP+1):
        R.append(add((1,mul(hd(d),B)),(-1,mul(hd(d-2),B)),(1,mul(hd(d-3),V)),
                     (-1,mul(hd(d+1),V)),(int(d==0),T2)))
        F.append(add((1,mul(hd(d),T3)),(-1,mul(hd(d+1),T2)),(1,mul(hd(d+2),V)),(-1,hd(d+3)),
                     (-1,mul(hd(d-2),T3)),(1,mul(hd(d-3),T2)),(-1,mul(hd(d-4),V)),(1,hd(d-5))))
    assert all(sum(z)==0 for z in (R[0],R[1],F[0]))
    return T,R,F


def sym_particles(letters,minimum):
    powers=[None]+[[adams(letters[d],k) for d in range(minimum,CAP//k+1)]
                   for k in range(1,MAXN+1)]
    hs=[[1]+[0]*CAP]
    for n in range(1,MAXN+1):
        row=[0]*(CAP+1)
        for k in range(1,n+1):
            for d,x in enumerate(powers[k],minimum):
                offset=k*d
                if k==n:row[offset]+=x
                else:
                    for w in range((n-k)*minimum,CAP-offset+1):
                        row[offset+w]+=x*hs[n-k][w]
        row=[fold(x) for x in row]
        assert all(x%n==0 for x in row)
        hs.append([x//n for x in row])
    return hs


@lru_cache(None)
def orbits():
    left=set(combinations(range(1,(N+1)//2),5));out=[]
    for x in sorted(left.copy()):
        if x not in left:continue
        orbit={tuple(sorted(min(k*a%N,(-k*a)%N) for a in x)) for k in range(1,(N+1)//2)}
        assert orbit<=left
        left-=orbit;out.append((x,len(orbit)))
    assert not left and sum(n for _,n in out)==comb(15,5)
    return out


def weyl_dimension(shape):
    r=[2*x+1 for x in reversed(range(5))]
    w=[2*v+x for v,x in zip(shape,r)]
    from fractions import Fraction as Q
    a=prod(Q(x,y) for x,y in zip(w,r))
    a*=prod(Q(w[i]**2-w[j]**2,r[i]**2-r[j]**2) for i in range(5) for j in range(i+1,5))
    assert a.denominator==1
    return int(a)


def single(point,check=False):
    T,R,F=parts(point)
    if check:
        for d in range(1,CAP+1):
            assert sum(F[d])==weyl_dimension((d,1,1,1,0))
            if d>=2:assert sum(R[d])==weyl_dimension((d,2,0,0,0))
    H=sym_particles(R,2);C=sym_particles(F,1)
    w=ONE.copy()
    for i,a in enumerate(point):
        for root in [a]+[a+s*b for b in point[:i] for s in (1,-1)]:
            w=[2*x-y-z for x,y,z in zip(w,shift(w,root),shift(w,-root))]
    def weights(ch):
        return [sum(v*w[(-i-j)%N] for j,v in enumerate(ch)) for i in range(N)]
    dot=lambda a,b:sum(x*y for x,y in zip(a,b))
    et=[weights(wedge(T,j)) for j in range(12)]
    ctrl=[w[0],dot(et[1],wedge(T,1)),dot(et[3],wedge(T,3)),dot(weights(F[1]),F[1]),dot(weights(R[2]),R[2])]
    out=[]
    for n in range(4,MAXN+1):
        row=[]
        for h in range(n+1):
            c=n-h;val=0
            for j in range(min(11,CAP-(2*h+c))+1):
                v=fold(sum(H[h][d]*C[c][CAP-j-d] for d in range(2*h,CAP-j-c+1)))
                val+=(-1)**j*dot(et[j],unpack(v))
            row.append(val)
        out.append(row)
    return ctrl,out


def certificate():
    t=process_time();den=(N-1)*N**4
    ctr=[0]*5;sums=[[0]*(n+1) for n in range(4,MAXN+1)]
    for i,(p,m) in enumerate(orbits()):
        if any((d/c).is_file() for d in (ROOT.parent,ROOT.parents[1]) for c in ('STOP','PAUSE')):
            raise RuntimeError('STOP or PAUSE')
        ctrl,rows=single(p,check=i%16==0)
        ctr=[a+m*b for a,b in zip(ctr,ctrl)]
        sums=[[a+m*b for a,b in zip(left,right)] for left,right in zip(sums,rows)]
    assert ctr==[den]*5
    assert all(v%den==0 for row in sums for v in row)
    counted=[[v//den for v in row] for row in sums]
    # At n>=7 the total-momentum Koszul and generic-saturation depth proof applies.
    assert all(v>=0 for row in counted[3:] for v in row)
    # Majorant for all packed intermediate coefficients: labelled raw letters without equations,
    # allowing even degree zero on either species, dominate the total dimension componentwise.
    one=[231*comb(10+d,10) for d in range(CAP+1)]
    prodrow=[1]+[0]*CAP
    maxima=[]
    for n in range(1,MAXN+1):
        prodrow=[sum(one[j]*prodrow[w-j] for j in range(w+1)) for w in range(CAP+1)]
        maxima.append(max(prodrow))
    bits=(16*max(maxima)).bit_length()
    assert bits<BITS
    return {'torus_order':N,'maximum_coordinate_exponent':29,'packing_bits':BITS,
            'signed_Newton_majorant_bits':bits,'Weyl_Galois_orbits':len(orbits()),'Weyl_controls':[x//den for x in ctr],
            'degree':CAP,'physical_dimensions_by_number_of_gravitons':{str(n):counted[n-4] for n in (7,8,9)},
            'small_valence_virtual_Euler_character_only':{str(n):counted[n-4] for n in (4,5,6)},
            'CPU_seconds':round(process_time()-t,4)}


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--verify',action='store_true');p.add_argument('--sample',action='store_true')
    args=p.parse_args()
    if args.sample:
        c,r=single(orbits()[0][0],True);print(len(orbits()),c,r[-1],flush=True)
    else:
        z=certificate();path=ROOT/'B15-boson-dimensions.json'
        if args.verify:
            actual=json.loads(path.read_bytes())
            assert {k:v for k,v in z.items() if k!='CPU_seconds'}=={k:v for k,v in actual.items() if k!='CPU_seconds'}
            print('All ambient integer physical characters agree.',z['CPU_seconds'],flush=True)
        else:
            path.write_bytes((json.dumps(z,sort_keys=True,indent=2)+'\n').encode())
            print(json.dumps(z),flush=True)
