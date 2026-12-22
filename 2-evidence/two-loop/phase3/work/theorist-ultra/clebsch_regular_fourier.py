"""Exact recalibration on Fourier ensembles with a common one-charged regular recoil and a fixed nondegenerate nine-plane."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import gcd,lcm
from functools import reduce
import json,sys,numpy as np
from clebsch_fourier_exact import hc,run,expand_rule,build_jobs
from charged_recoil_geometry import margins,bad
from clebsch_fourier_margin import frames

def improved(choice):
    old=json.loads((hc.HERE/'clebsch-fourier-214-detector.json').read_text());table=np.load(hc.HERE/'clebsch-fourier-214-integers.npz')
    idx={tuple(key):i for i,key in enumerate(old["support"])};labels=list(map(tuple,choice['labels']))
    delta=[key for key in labels if key not in idx];small={**choice,"labels":[list(v) for v in delta]}
    aa,yy=build_jobs(small);repl={k:j for j,k in enumerate(delta)}
    a=np.stack([table['binary'][idx[k]] if k in idx else aa[repl[k]] for k in labels])
    y=np.array([table['source80'][idx[k]] if k in idx else yy[repl[k]] for k in labels],np.int64)
    print("updated integer rows",len(delta),"from prior 214-ensemble rule",flush=True)
    return a,y
def recoil(data):
    ref=np.array([4,2,2,3]);basis=np.array([[1,-2,0,0],[0,1,-1,0],[0,3,0,-2]],np.int64);dirs=set();allq=[];total=0
    for j,(g,i) in enumerate(data["support"]):
        m,n=map(tuple,data['margins'][g]);v=np.array(data['frames'][str(i)],np.int64)
        nbad,H,ss=bad(v,m,n);assert not nbad;mp=data['center_maps'][j];f=list(map(Q,mp['ell']));de=lcm(*(x.denominator for x in f))
        z=ss*de+(ss@np.array([int(x*de) for x in f]))[:,None]*np.array(mp['delta'])[None,:]
        allq.append((z,de));proj=z@basis.T;total+=len(ss)
        for row in set(map(tuple,proj)):
            d=gcd(*row);assert d
            if next(x for x in row if x)<0:d=-d
            dirs.add(tuple(int(x)//d for x in row))
    tests=np.array(list(dirs),np.int64);v=None
    for radius in range(1,70):
        for t in product(range(-radius,radius+1),repeat=3):
            if max(map(abs,t))!=radius or next(x for x in t if x)<0:continue
            if np.all(tests@np.array(t)):v=np.array(t)@basis;break
        if v is not None:break
    assert v is not None and not v@ref
    d=gcd(*map(int,v));v//=d
    j=next(i for i,x in enumerate(v) if x);a=[Q(0)]*4;a[j]=Q(1,int(v[j]))
    low=min(Q(int(abs(z@v).min()),de) for z,de in allq);assert low>0
    print("one common charged recoil",v.tolist(),"min abs single contraction",low,"subset margins",total,"distinct hyperplanes",len(dirs),flush=True)
    return dict(covector=v.tolist(),dual_test_vector=list(map(str,a)),lower_bound_abs_p_dot_rho=str(low),
                subset_margin_cases=total,distinct_forbidden_hyperplanes=len(dirs),reference_total=ref.tolist(),
                nine_plane="Orthogonal complement of the unit spectator n and N=e4+f4-a. The charged momenta are b=e4+rho and c=-H-b.")
def enrich(out):
    d=expand_rule(out);d['charged_recoil']=recoil(d);return d
if __name__=="__main__":
    run(choice_name='clebsch-regular-selected.json',data_name='clebsch-regular-integers.npz',
        out_name='clebsch-regular-detector.json',builder=improved,enrich=enrich)

