"""Rational five-ray interpolation and conserving diagonal-cluster fixtures for three-plane Ward sections."""
from pathlib import Path
from math import prod
from fractions import Fraction as F
from itertools import combinations,combinations_with_replacement
from hashlib import sha256
import random,json,sys
ROOT=Path(__file__).resolve().parent;P=65521
def sample(seed,k,sign):
    rng=random.Random(seed);a=[[F(0) for _ in range(k)] for __ in range(2)]
    plus=[i for i,z in enumerate(sign) if z==1];minus=[i for i,z in enumerate(sign) if z==-1]
    for h in (0,1):a[h][plus[h]]=a[h][minus[h]]=F(1)
    ops=[]
    for _ in range(4*k):
        i,j=sorted(rng.sample(range(k),2));t=F(rng.choice([-3,-2,-1,1,2,3]),rng.choice([4,5,6,7]))
        v=sign[i]*sign[j];d=1+v*t*t;c=(1-v*t*t)/d;s=2*t/d
        for row in a:row[i],row[j]=c*row[i]+s*row[j],-v*s*row[i]+c*row[j]
        ops.append([i,j,t.numerator,t.denominator])
    assert all(sum(sign[h]*a[i][h]*a[j][h] for h in range(k))==0 for i in (0,1) for j in (0,1))
    return a,ops
def brackets(a):
    return [a[0][i]*a[1][j]-a[1][i]*a[0][j] for i,j in combinations(range(len(a[0])),2)]
def mod(x):return x.numerator*pow(x.denominator,-1,P)%P
def pivot(basis,v):
    v=list(v)
    for j in sorted(basis):
        t=v[j]
        if t:v=[(x-t*y)%P for x,y in zip(v,basis[j])]
    k=next((i for i,t in enumerate(v) if t),None)
    if k is None:return False
    s=pow(v[k],-1,P);basis[k]=[x*s%P for x in v];return True
def unit(d,index):
    # Positive nonzero rational coordinates, Euclidean squared norm one.
    if d==1:return [F(1)]
    t=[F(j+1,2*d*d+index) for j in range(d-1)];s=sum(u*u for u in t)
    c=[(1-s)/(1+s),*(2*u/(1+s) for u in t)]
    assert all(c) and sum(u*u for u in c)==1
    return c
def cluster(a,sign,parts):
    waves=[];classes=[]
    for ix,k in enumerate(parts):
        c=unit(k,ix)
        for x in c:
            u=x*a[0][ix];v=x*a[1][ix];waves.append((sign[ix]*u*u,sign[ix]*u*v,sign[ix]*v*v));classes.append(ix)
    n=len(waves);allmask=(1<<n)-1;extra=[];forced=0
    assert all(sum(v[i] for v in waves)==0 for i in range(3))
    for mask in range(1,allmask):
        if mask.bit_count()<2 or (allmask^mask).bit_count()<2 or mask>allmask^mask:continue
        ids=[i for i in range(n) if mask>>i&1];u,v,w=[sum(waves[i][j] for i in ids) for j in range(3)]
        if u*w!=v*v:continue
        antic=[i for i in range(n) if i not in ids]
        if min(len({classes[i] for i in ids}),len({classes[i] for i in antic}))==1:forced+=1
        else:extra.append(mask)
    return dict(cluster_sizes=parts,forced_channels_up_to_complement=forced,additional_null_channels=extra)
def run(save):
    sign=(1,1,1,-1,-1);basis={};sites=[];first=None;tested=0
    for s in range(21599,22099):
        a,ops=sample(s,5,sign);b=brackets(a)
        if not all(b):continue
        z=list(map(mod,b));v=[x*y%P for i,x in enumerate(z) for y in z[i:]];tested+=1
        if pivot(basis,v):
            sites.append(dict(seed=s,rotations=ops,quadratic_row_modp=v))
            if first is None:first=a
        if len(sites)==35:break
    assert len(sites)==35
    fixtures=[]
    for v in combinations_with_replacement(range(1,6),5):
        if sum(v)==9:
            f=cluster(first,sign,tuple(reversed(v)));assert not f['additional_null_channels'];fixtures.append(f)
    assert len(fixtures)==5
    z=dict(prime=P,signed_metric=sign,quadratic_monomials=55,rank=len(sites),pivots=sorted(basis),candidate_sites_tested=tested,sites=sites,
           nine_leg_partitions=fixtures,input_sha256={Path(__file__).name:sha256(Path(__file__).read_bytes()).hexdigest()})
    if save:(ROOT/'five-ray-ward-sites.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print(len(sites),tested,fixtures)
if __name__=='__main__':run('--save' in sys.argv)
