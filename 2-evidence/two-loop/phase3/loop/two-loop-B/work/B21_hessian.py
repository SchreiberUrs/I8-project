"""Exact first variation of the stationary bosonic equations in independent metric and three-form fields."""
import argparse
from copy import copy
from fractions import Fraction as F
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import lcm
from pathlib import Path
import gzip
from B21_common import WORK,controls,record,timing,sha256,perf_counter,process_time,json
from A0022_boson_tree import Packet,subsets,indices,trace,dualform,zero,deriv,accum,contract
from A0022_compiled_maxwell import all_sources,source,IDX
from A0021_fixture import eta,dual,dot
from flint import fmpq,fmpq_mat
import numpy as np

HS=list(combinations_with_replacement(range(11),2))
CS=list(combinations(range(11),3));BITS=[sum(1<<i for i in t) for t in CS]
# Lower-index virtual momenta of the probe, in the Witt basis.
K=(2,-1,1,3,2,1,2,1,-1,3,1)
NN=128
Z=zero(11,11)


def base():
    s=json.loads((WORK/'B21-site.json').read_bytes())
    h={};c={}
    for i in range(7):
        row=s['currents'][(1<<i)-1]
        m=zero(11,11)
        for ix,v in row['metric']:m[ix//11,ix%11]=fmpq(v)
        h[i]=m;c[i]={int(k):fmpq(v) for k,v in row['three_form'].items()}
    p=[np.asarray(z,dtype=np.int64) for z in s['momenta'][:7]]
    b=Packet(p,h,c)
    for row in s['currents']:
        f,g=b.value(row['mask'])
        assert {str(k):v for k,v in f.items()}==row['three_form']
        assert [list(x) for x in g]==row['metric']
    return b


def metric_column(i):
    h=zero(11,11);a,b=HS[i];h[a,b]=h[b,a]=1;return h


def init_extension(bg,k):
    test=copy(bg);test.n=8
    test.P=bg.P+[tuple(x+y for x,y in zip(p,k)) for p in bg.P]
    for name,val in vars(bg).items():
        if isinstance(val,dict):setattr(test,name,val.copy())
    return test


def metric_density(bg,R,limit=127):
    # Linearized Euler density dS/dg_ab = -V (U R U - U tr(U R)/2) at a stationary solution.
    # R is the variation of the trace-reversed Ricci equation.
    stages={};core={};out={}
    for m in subsets(limit):
        right=sum((R[s]*bg.inv[m^s] for s in subsets(m)),start=Z)
        tr=trace(right);stages[m]=right-(tr/2)*fmpq_mat(np.eye(11,dtype=int).tolist())
        core[m]=-sum((bg.inv[s]*stages[m^s] for s in subsets(m)),start=Z)
        out[m]=sum((bg.V[s]*core[m^s] for s in subsets(m)),start=Z)
        assert out[m]==out[m].transpose()
    return out


def linear(bg,k,H,C,limit=127,with_flux_density=False):
    test=init_extension(bg,k);rr={};jj={}
    for m in subsets(limit):
        n=m|NN;test.h[n]=Z if m else H;test.c[n]={} if m else C
        test.refresh(n);rr[m],jj[m]=test.source(n)
    metric=metric_density(bg,rr,limit)
    if not with_flux_density:return metric,jj
    densities={}
    for m in subsets(limit):
        v={}
        for s in subsets(m):
            t=m^s
            accum(v,test.up[t|NN],bg.V[s])
            if t:accum(v,bg.up[t],test.V[s|NN])
        densities[m]=v
    return metric,jj,densities


def flat_incidence(bg,k,col,rr,jj):
    if col<66:return
    b=BITS[col-66];f=deriv(k,{b:fmpq(1)});den=all_sources(bg,f,127)
    for m in (1,3,5,17,31,33,63,64,95,127):
        H,C=source(bg,m,k,f,den[m]);v=H.copy()
        for z,c in C.items():v[z]=v.get(z,0)+c
        assert {z:x for z,x in v.items() if x}==jj[m]


def convert(m,j):
    h=[((1 if a==b else 2)*m[a,b]) for a,b in HS]
    return h+[j.get(mask,0) for mask in BITS]


def probe():
    bg=base();t=perf_counter();examples=[];clocks=[]
    for col in (0,17,66+54):
        t0=perf_counter();H=metric_column(col) if col<66 else Z
        C={} if col<66 else {BITS[col-66]:fmpq(1)}
        rr,jj=linear(bg,K,H,C);flat_incidence(bg,K,col,rr,jj)
        clocks.append(perf_counter()-t0)
        for m in (3,19,66,127):
            out=convert(rr[m],jj[m]);choice=next((i for i,v in enumerate(out) if v),None)
            if choice is None:continue
            kr=tuple(-a-b for a,b in zip(K,bg.P[m]))
            Hr=metric_column(choice) if choice<66 else Z
            Cr={} if choice<66 else {BITS[choice-66]:fmpq(1)}
            a,b=linear(bg,kr,Hr,Cr,m)
            v=convert(a[m],b[m])[col]
            assert v==out[choice],(col,m,choice,v,out[choice])
            examples.append([col,m,choice,str(v)])
    print('probe component seconds',clocks,'checks',examples,'time',perf_counter()-t,flush=True)
    return examples


if __name__=='__main__':
    probe()
