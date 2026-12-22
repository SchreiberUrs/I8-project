"""Forbidden seven-wave soft projections for a zero-quartic compact-circle sextic."""
from B9_compact_six import W,S
import verify_seven_scalar_gradient as grad
import verify_six_wave_lift as spin
from fractions import Fraction as Q
from collections import defaultdict
from itertools import combinations
from functools import cache
from pathlib import Path
from math import lcm
import hashlib,json,sys

pair=tuple(combinations(range(4),2))
ix={s:i for i,s in enumerate(pair)}
N=[int(i in ((0,3),(1,2))) for i in pair]
def eps(per):
    return (-1)**sum(u>v for u,v in combinations(per,2))
H=[[eps(i+j) if set(i).isdisjoint(j) else 0 for j in pair] for i in pair]
assert [sum(row[i]*N[i] for i in range(6)) for row in H]==N
VEC={grad.mask((*i,*(4+x for x in j))):(a,b) for a,i in enumerate(pair) for b,j in enumerate(pair)}
nform={m:Q(N[a]*N[b],2) for m,(a,b) in VEC.items() if N[a]*N[b]}

def with_direction(p):
    a,b=VEC[p]
    # A two-left, two-right four-form is a linear map on Λ²L by evaluation.
    sym=[[Q(int(i==a and j==b)+H[i][b]*H[a][j],2) for j in range(6)] for i in range(6)]
    sn=[sum(x*y for x,y in zip(row,N)) for row in sym]
    rowN=[sum(N[i]*sym[i][j] for i in range(6)) for j in range(6)]
    z=[[Q(sn[i]*N[j]-N[i]*rowN[j],2) for j in range(6)] for i in range(6)]
    # For so(Λ²L)=sl(L), a partial contraction of the induced two-form action gives 2A.
    mat={}
    for i in range(4):
        for j in range(4):
            x=sum(Q(1 if (i<k)==(j<k) else -1,2)*z[ix[tuple(sorted((i,k)))]][ix[tuple(sorted((j,k)))]]
                  for k in range(4) if i!=k and j!=k)
            if x:mat[i,j]=x;mat[4+j,4+i]=-x
    for s,(i,j) in enumerate(pair):
        for t,(u,v) in enumerate(pair):
            x=mat.get((i,u),0)*int(j==v)-mat.get((j,u),0)*int(i==v)
            x+=mat.get((j,v),0)*int(i==u)-mat.get((i,v),0)*int(j==u)
            assert x==z[s][t]
    return grad.pairing(nform,{p:1}),mat

NORM={p:with_direction(p) for p in VEC}
assert sum(NORM[m][0]*v for m,v in grad.W.items())==1

def add(d,k,v):
    for m,t in v.items():d[m]+=k*t


def project(rows,soft,m,c):
    q=m.bit_count()//2
    if q==6:
        # Dualize both residual rows and the soft form with the invariant volume.
        a=m&255;b=m>>8
        c*=grad.wedge_pair(a,255^a)*grad.wedge_pair(b,255^b)*grad.wedge_pair(soft,255^soft)
        m=(255^a)|((255^b)<<8);soft=255^soft;q=2;off=6
    else:off=q
    if q==2:
        for i in range(8):
            z,sg=spin.action(soft | (m<<8),((True,i),(False,8+i)))
            if sg:rows[(off,z)]+=c*sg
    elif q==4:
        x=grad.wedge_pair(soft,m&255)
        if x:rows[(off,m>>8)]+=c*x


def build(cand):
    # Components of the gradient are z,1/z times constant or genus, and
    # radius/volume, B-frame, normal rotation, logarithmic radius derivative.
    labels=('plus','plusg','minus','minusg','volume','B','angle','radius')
    out={t:defaultdict(Q) for t in labels}
    for p in grad.FOUR:
        l=(p&15).bit_count();d={t:defaultdict(Q) for t in labels}
        def act(mat):return grad.matrix_action(mat,cand,(0,8))
        if l==2:
            add(d['volume'],grad.pairing(grad.W,{p:1}),cand)
            add(d['B'],Q(1,2),act(grad.WITH_W[p]))
            rad,ang=NORM[p]
            add(d['angle'],1,act(ang));add(d['radius'],rad,cand)
        elif l in (1,3):
            add(d['plus'],1,act(grad.WITH_U[p]));add(d['minus'],1,act(grad.WITH_V[p]))
        else:
            cat='minus' if l==4 else 'plus'
            add(d[cat],6,cand);add(d[cat+'g'],-1,cand)
            add(d[cat],Q(-1 if l==4 else 1,2),act(grad.H))
        sf=255^p;sg=grad.wedge_pair(sf,p)
        for t in labels:
            for m,c in d[t].items():
                if c:project(out[t],sf,m,c*sg)
    return {t:{k:v for k,v in vv.items() if v} for t,vv in out.items()}


def basics():
    inp=W/'B9-compact-six.json';d=json.loads(inp.read_bytes())['by_sign']
    allc={}
    for k,src in d.items():
        c=[{int(m):Q(v) for m,v in q.items()} for q in src['candidates']]
        c=[q for q in c if all((m&0xf0f).bit_count()%2==0 for m in q)]
        allc[int(k)]=[build(v) for v in c]
    return allc


def matrix(cores,g,delta,ang,power,z):
    cols=[]
    for k in cores:
        out=defaultdict(Q)
        terms={'plus':z,'plusg':z*g,'minus':1/z,'minusg':g/z,'volume':delta*g,
               'B':delta,'angle':delta*ang,'radius':delta*power}
        for t,coeff in terms.items():add(out,coeff,k[t])
        cols.append(out)
    keys=sorted(set().union(*(set(c) for c in cols)))
    return keys,[[v.get(k,0) for v in cols] for k in keys]


def exact_piv(rows):
    out={};ix=[]
    for i,src in enumerate(rows):
        v=list(map(Q,src))
        for j in sorted(out):
            if v[j]:
                q=v[j];v=[x-q*y for x,y in zip(v,out[j])]
        j=next((j for j,a in enumerate(v) if a),None)
        if j is not None:
            out[j]=[a/v[j] for a in v];ix.append(i)
            if len(ix)==len(v):break
    return ix


def print_ranks(cores):
    for k,X in cores.items():
        for g,powr in ((2,0),(2,2),(3,0)):
            rr={}
            for d in (1,-1):
                for a in (1,-1):
                    keys,M=matrix(X,g,d,a,powr,Q(1))
                    pp=exact_piv(M);rr[(d,a)]=(len(pp),[keys[i] for i in pp])
            print('frame/genus/radial',k,g,powr,rr,flush=True)


if __name__=='__main__':print_ranks(basics())

