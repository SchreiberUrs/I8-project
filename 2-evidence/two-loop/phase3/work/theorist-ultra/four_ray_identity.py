"""Expand the complete physical comparison on four independent momentum rays with arbitrary univariate jet vectors."""
from clebsch_jet_probe import np,hc,upper_graphs,source_graphs
from four_rays import jets,proper
from itertools import product,permutations,combinations
from collections import Counter
from functools import cache
from hashlib import sha256
from time import monotonic
import json,sys
OUT=hc.HERE/'four-ray-comparison.json'
def sign(p):return (-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])
E=np.zeros((4,4,4,4),np.int8)
for p in permutations(range(4)):E[p]=sign(p)
T=np.zeros((4,4,4),np.int8);L=np.zeros((4,4,4),np.uint8)
for i,j,k in product(range(4),repeat=3):
    if len({i,j,k})==3:
        l=6-i-j-k;T[i,j,k]=E[i,l,j,k];L[i,j,k]=l
def power(d,i,l):return 16*(d-1)+4*i+l
@cache
def assignments(r,sewn):
    # Fix the two root rays to {0,1}; sum over the six pairs by signed permutation afterwards.
    if sewn:
        return np.array([v[:2]+(a,)+v[2:]+(1-a,) for v in product(range(4),repeat=6) for a in (0,1)],np.uint8).T
    masks=[w for w in product((0,1),repeat=r) if len(set(w))==2]
    return np.array([v+w for v in product(range(4),repeat=6) for w in masks],np.uint8).T
def packed(vals):
    a=np.stack(vals,axis=1);a.sort(axis=1);out=np.zeros(len(a),np.uint64)
    for j in range(8):out|=a[:,j].astype(np.uint64)<<(8*j)
    return out
def add(out,z,s):
    u,k=np.unique(z,return_inverse=True);v=np.bincount(k,weights=s).astype(np.int64)
    return zip(u[v!=0].tolist(),v[v!=0].tolist())
def graph(g,sewn):
    ct=Counter(g);sites=(0,1,3,4,5,6) if sewn else tuple(range(6));r=0 if sewn else ct[6];a=assignments(r,sewn)
    target=[];j=6
    for v in g:
        if not sewn and v==6:target.append(j);j+=1
        else:target.append(v)
    fac=np.ones(a.shape[1],np.int16);ids=[]
    for k,s in enumerate(sites):
        i=a[s];j=a[target[2*k]];l=a[target[2*k+1]];fac*=T[i,j,l];ids.append(power(ct[s],i,L[i,j,l]))
    keep=fac!=0;ids=[x[keep] for x in ids];fac=fac[keep]
    if sewn:i=a[2,keep];j=a[7,keep];u=ct[2];v=ct[7]
    else:i=np.zeros(len(fac),np.uint8);j=1+i;v=np.sum(a[6:,keep],axis=0).astype(np.uint8);u=r-v
    counts=Counter()
    for l,t in ((2,3),(3,2)):
        q=packed(ids+[power(u,i,l),power(v,j,t)]);c=fac*E[i,l,j,t]
        counts.update(dict(add(counts,q,c)))
    return counts
def decode(k):return tuple((k>>(8*j))&255 for j in range(8))
def project(inter):
    acc=Counter()
    for i,j in combinations(range(4),2):
        p=(i,j)+tuple(k for k in range(4) if k not in (i,j));s=sign(p)
        tab=[power(w//16+1,p[(w//4)%4],p[w%4]) for w in range(80)]
        for w,v in inter.items():
            if v:acc[tuple(sorted(tab[k] for k in decode(w)))]+=s*v
    return {w:v for w,v in acc.items() if v},len(acc)
def run(save,test):
    st=monotonic();z=json.loads(OUT.read_bytes());c=list(map(int,z['raw_binary_coefficients']));y=int(z['source80_factor'])
    if test:c=[int(j in (0,29,221,688)) for j in range(787)];y=3
    S,W=source_graphs();A=[(tuple(g),v,False) for g,v in zip(upper_graphs().reshape(-1,12),c) if v]+[(tuple(g),-w*y,True) for g,w in zip(S,W) if w]
    inter=Counter()
    for g,v,s in A:
        for w,c0 in graph(g,s).items():inter[w]+=v*c0
    poly,n=project(inter)
    if test:
        rng=np.random.default_rng(83273);vals=[]
        for d in range(7):
            t=rng.integers(-1,2,(1,4,4))
            if 1<=d<=5:vals+=t.ravel().tolist()
        from math import prod
        actual=sum(v*prod(vals[j] for j in w) for w,v in poly.items());a=proper(jets(1,0,0),0)[0];expected=sum(v*k for v,k in zip(c,a[:-1]))-y*a[-1]
        assert actual==expected,(actual,expected);print('four-ray independent substitution',actual,'control coefficients',len(poly));return
    assert not poly,list(poly.items())[:3]
    r=dict(weighted_graphs=len(A),active_raw_coefficients=sum(map(bool,c)),root_pair_keys=len(inter),root_pair_survivors=sum(v!=0 for v in inter.values()),collected_monomials=n,nonzero_coefficients=len(poly),relation_sha256=sha256(OUT.read_bytes()).hexdigest(),seconds=round(monotonic()-st,1))
    if save:(hc.HERE/'four-ray-symbolic.json').write_text(json.dumps(r,indent=2)+'\n',encoding='ascii')
    print(r,flush=True)
if __name__=='__main__':run('--save' in sys.argv,'--test' in sys.argv)

