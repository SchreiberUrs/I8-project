"""Sew every de Donder and Maxwell component of the dressed Pauli-Pauli HHC sunset."""
from fractions import Fraction as Q
from hashlib import sha256
from math import factorial,prod
from pathlib import Path
from time import perf_counter
import argparse
import gzip
import json
import numpy as np
from B19_pauli_data import WORK,AW,HIDX,CIDX,SIDX,DUAL,EX,E2I,publish
from B19_curves import add,dot

N=66
C=165
SIZE=2211*C*18
I=np.arange(N)
hi={t:i for i,t in enumerate(HIDX)}
hperm=[hi[tuple(sorted((DUAL[i],DUAL[j])))] for i,j in HIDX]
main=np.array([9*(1+int(i==j)) for i,j in HIDX])
trace=np.array([int(j==DUAL[i]) for i,j in HIDX])
cp=[];cs=[]
for tri in CIDX:
    t=[DUAL[x] for x in tri];cp.append(CIDX.index(tuple(sorted(t))))
    cs.append((-1)**sum(a>b for i,a in enumerate(t) for b in t[i+1:]))
cs=np.array(cs)
upper=np.triu_indices(N);rows=np.zeros((N,N),dtype=np.int64)
rows[upper]=np.arange(2211);rows=rows+np.triu(rows,1).T


def propagator(a):
    # Axis zero is a symmetric world-index metric. The trace coefficients and
    # symmetric-pair orientation are defined directly in the independent-entry basis.
    return main[:,None,None]*a[hperm]-2*trace[:,None,None]*a[trace==1].sum(axis=0)[None,:,:]


def exact_product(x,y):
    ix=(x!=0)&(y!=0);a=x[ix];b=y[ix]
    if len(a)==0:return 0
    scale=int(max(abs(a)))*int(max(abs(b)))
    if scale*len(a)<2**62:return int(a@b)
    return sum(i*j for i,j in zip(map(int,a),map(int,b)))


def half(k):
    v=Q(1)
    for i in range(k):v*=Q(2*i+1,2)
    return v


def period():
    # Convolve the first two scalar lines. Use one normal component of
    # r_mu r_nu on the last line, and P normal component is zero.
    return -Q(9,4*factorial(9))*half(4)**2*half(5)/half(15)


def run(rank,tag):
    file=WORK/f'B19-pauli-endpoints-{rank}-{tag}.bin.gz'
    fixture=json.loads((WORK/'B19-pauli-inputs.json').read_bytes())['fixtures'][int(rank==8)]
    ps=fixture['momenta'];ref=json.loads((AW/'A0021-pauli-volume.json').read_bytes())
    with gzip.open(file,'rb') as f:
        mats=[np.frombuffer(f.read(SIZE*8),dtype='<i8').reshape(2211,C,18) for _ in SIDX]
        assert not f.read(1)
    # Verify arithmetic bounds on the two denominator-cleared propagator actions.
    maxval=max(int(np.max(abs(x))) for x in mats)
    assert maxval*(18+2*int(trace.sum()))**2<2**62
    from collections import Counter
    terms=[];total=Q();nonzero=0;prefix=[]
    for f in range(3):
        i,j=SIDX[f];k,l=SIDX[5-f]
        stat=(-1)**sum(a>b for pos,a in enumerate((i,j,k,l)) for b in (i,j,k,l)[pos+1:])
        hdot=[]
        for index,(nu,nv,nz) in enumerate(EX):
            e2=(2-nu,2-nv,1-nz);comp=E2I[e2]
            x=mats[f][:,:,index][rows]
            y=mats[5-f][:,:,comp][rows][:,:,cp]*cs
            y=propagator(propagator(y).swapaxes(0,1)).swapaxes(0,1)
            integ=exact_product(x,y)
            mul=prod(factorial(a) for a in (nu,nv,nz,*e2))
            hdot.append(Q(integ*mul,4**9*18**2))
        for mask in range(32):
            e=((mask&3).bit_count(),(mask&12).bit_count(),mask>>4)
            p=add(ps[5+i],ps[5+j],*(ps[t] for t in range(5) if mask>>t&1))
            mass=dot(p,p);assert mass
            term=-stat*mass**9*hdot[E2I[e]];total+=term;nonzero+=bool(term)
            terms.append([i,j,k,l,mask,mass,str(hdot[E2I[e]]),str(term)])
            if rank==4 and tag=='density':
                old=ref['partitions'][32*f+mask]
                assert old[1:3]==[mask,mass] and term==Q(old[-1])
        prefix.append(str(sum(Q(t[-1]) for t in terms[-32:])))
    q=period();assert q==Q(ref['primitive_bubble_factor'])
    ans=q*total
    if rank==4 and tag=='density':assert ans==Q(ref['normal_residue'])
    return {'rank':rank,'frame_differentiation':tag,'proper_partitions':len(terms),'nonzero':nonzero,
            'period_factor':str(q),'full_kinematic_sums_by_spin_pair':prefix,'kinematic_sum':str(total),
            'stripped_normal_residue':str(ans),'maximum_open_integer':maxval,'partitions':terms,
            'propagating_components':{'metric_1':66,'metric_2':66,'three_form':165},
            'scope':'Pauli at both endpoints, all local metric variations indicated by the tag, no internal line insertions; common vertex and identical-line factors stripped as in A21.'}


if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('--verify',action='store_true');opt=cli.parse_args()
    st=perf_counter()
    o=[run(4,'density'),run(4,'full'),run(8,'full')]
    publish('B19-pauli-sunset.json',{'tests':o},opt.verify)
    print([(v['rank'],v['frame_differentiation'],v['nonzero'],v['stripped_normal_residue']) for v in o],round(perf_counter()-st,4))

