"""Exact rank-one neutral pairs and the signed eight-leg tensor for the saturated ghost cycle."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations,product
from math import gcd,prod,lcm
from hashlib import sha256
from zipfile import ZipFile
import argparse
import json
import numpy as np
from B18_flags import WORK,publish
from B19_pauli_data import gammas,DUAL
from B10_contact_exact import PACK,SEP,D2,neutral,strength,matchings,sg,as_dict
from B10_protected_tensor import geom,det

G=gammas()
ZERO=np.zeros((32,32),dtype=np.int64)
@cache
def blade(mask):
    if not mask:return np.eye(32,dtype=np.int64)
    bit=mask&-mask;i=bit.bit_length()-1;m=mask^bit;j=DUAL[i]
    v=G[i]@blade(m)
    if m>>j&1:v-=(-1)**((m% (1<<j)).bit_count())*blade(m^(1<<j))
    return v

def mat(z):
    return sum((int(c)*blade(sum(1<<i for i in k)) for k,c in z.items()),ZERO.copy())

def slash(p):return sum((int(v)*g for v,g in zip(p,G) if v),ZERO.copy())
def dot(p,q):return sum(v*q[j] for v,j in zip(p,DUAL))
def add(p,q):return tuple(a+b for a,b in zip(p,q))
def sc(s,p):return tuple(s*a for a in p)
def basis(i,n):return tuple(int(j==i) for j in range(n))
def norm(x):
    x=np.asarray(x,dtype=np.int64)
    z=next((int(v) for v in x.flat if v),0)
    if not z:return x,0
    c=gcd(*(int(v) for v in x.flat if v))*(1 if z>0 else -1)
    return x//c,c

def data():
    H,fx,w=geom()
    with ZipFile(PACK) as z:hs=json.loads(z.read('d9-ordinary-cut-coverage.json'))['geometries'][0]['center']
    sw=(-5,6,-5,6,0)
    ps=[tuple(22*v for v in h)+sc(int(i==8)-int(i==9),sw)+(0,) for i,h in enumerate(hs)]
    assert all(dot(p,p)==0 for p in ps) and not any(map(sum,zip(*ps)))
    waves=[[mat(strength(tuple(h)+(0,)*6,neutral(h,a))) for a in range(4)] for h in hs[:8]]
    charged=json.loads((WORK.parents[1]/'two-loop-A/work/A0012-onepoint-contact.json').read_bytes())['charged']
    ch=[]
    for src in charged:
        pols=[src['charged_C'] if j==src['orientation'] else src['physical']['C'] for j in range(2)]
        scale=[lcm(*(Q(c).denominator for _,c in p)) for p in pols]
        flux=[mat(strength(ps[j+8],as_dict(p,d))) for j,(d,p) in enumerate(zip(scale,pols))]
        ch.append((flux,scale,Q(src['trace_over_lift_volume'])))
    return H,fx,w,ps,waves,ch

def pairs(verify=True):
    H,fx,ww,ps,waves,ch=data()
    left={};right={};scalar={};zeros=0;tests=0
    for i in range(8):
        for j in range(8):
            if i==j:continue
            cache0=None
            for a,b in product(range(4),repeat=2):
                den=det(H[i],basis(a,4),H[j],basis(b,4))
                M=waves[j][b]@G[4]@waves[i][a]
                if not den:assert not M.any();zeros+=1
                else:
                    assert not (M%den).any()
                    z=M//den
                    if cache0 is not None:assert np.array_equal(z,cache0)
                    else:cache0=z
                if verify:
                    for k in range(11):
                        if k==4:continue
                        assert not (waves[j][b]@G[k]@waves[i][a]).any()
                    tests+=11
            if cache0 is None:continue
            v=cache0;x,y=map(int,np.argwhere(v)[0]);L,_=norm(v[:,y]);R,_=norm(v[x,:])
            c=int(v[x,y])//int(L[x]*R[y]);assert np.array_equal(c*np.outer(L,R),v)
            if j in left:assert np.array_equal(left[j],L)
            if i in right:assert np.array_equal(right[i],R)
            left[j]=L;right[i]=R;scalar[i,j]=c
    assert len(left)==len(right)==8
    M=list(matchings(tuple(range(8))));signed=[0]*len(M);nonzero_rows=0
    for row,w in zip(fx,ww):
        if not w:continue
        nonzero_rows+=1
        pol=row[2];D={(i,j):det(H[i],pol[i],H[j],pol[j]) for i,j in combinations(range(8),2)}
        for k,m in enumerate(M):signed[k]+=w*prod(D[pair] for pair in m)
    assert nonzero_rows==231 and sum(bool(z) for z in signed)==78
    doc=dict(momentum_scale=22,Clifford_basis_tests=tests,zero_basis_pairs=zeros,
             columns=[left[i].tolist() for i in range(8)],covectors=[right[i].tolist() for i in range(8)],
             signed_pair_scalars={f'{i},{j}':z for (i,j),z in scalar.items()},
             signed_matchings=[{'pairs':m,'weight':str(z)} for m,z in zip(M,signed)],
             support_of_105_signed_coefficients=78,neutral_rows=nonzero_rows)
    return doc

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--verify',action='store_true');args=ap.parse_args()
    v=pairs();publish('B19-upper-pairs.json',v,args.verify)
    print(v['Clifford_basis_tests'],len(v['signed_pair_scalars']),set(v['signed_pair_scalars'].values()),v['support_of_105_signed_coefficients'])
