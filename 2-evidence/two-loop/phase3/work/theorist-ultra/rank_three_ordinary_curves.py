"""Ordinary rational ten-wave curves in the fixed nine-plane of Memo 36, with a prescribed strict quadratic jet."""
from rank_three_quadratic_center import Q,dot,add,scale,image,det,transpose,hc,PAT,RHO,TARGET
from itertools import combinations
from random import Random
from hashlib import sha256
from fractions import Fraction
from math import prod
import json,sys
def rank(M):
    R=[list(map(Q,row)) for row in M];n=0
    for j in range(len(R[0])):
        k=next((k for k in range(n,len(R)) if R[k][j]),None)
        if k is None:continue
        R[n],R[k]=R[k],R[n];v=R[n][j];R[n]=[x/v for x in R[n]]
        for i in range(n+1,len(R)):
            v=R[i][j];R[i]=[x-v*y for x,y in zip(R[i],R[n])]
        n+=1
    return n
def tangent(p):return (p[0],p[2],p[3])
def normaldot(a,b):return a[0]*b[1]+a[1]*b[0]+a[2]*b[2]
def mass(X):return 2*dot(X[:3],X[3:6])+normaldot(X[6:],X[6:])
def subvecs(V):
    Qs=[(Q(0),)*len(V[0])]
    for v in V:Qs+= [add(z,v) for z in Qs]
    return Qs
def beta(X,rhs,rng,noise):
    out=[]
    for x,b in zip(X,rhs):
        pivot=next(i for i,y in enumerate(x) if y)
        y=[Q(rng.randrange(-7,8) if noise else 0) for _ in x];y[pivot]+=(b-dot(x,y))/x[pivot];out.append(tuple(y))
    # Solve conservation by shifts inside two linearly independent orthogonal planes.
    a=next(iter(range(len(X))));b=next(i for i,v in enumerate(X) if rank([X[a],v])==2)
    j=next(j for j in range(3) if X[a][j]);k=next(k for k in range(3) if X[a][j]*X[b][k]-X[a][k]*X[b][j])
    v=[Q(0)]*3;v[k]=X[a][j];v[j]=-X[a][k]
    err=tuple(-sum(t) for t in zip(*out));corr=scale(dot(X[b],err)/dot(X[b],v),v)
    out[a]=add(out[a],corr);out[b]=add(out[b],add(err,scale(-1,corr)))
    assert all(dot(x,y)==r for x,y,r in zip(X,out,rhs)) and not any(map(sum,zip(*out)))
    return out
def prepare(c,rng):
    P=[tangent(tuple(map(Q,p))) for p,m in zip(c['rank_three_frequencies'],PAT) for _ in range(m)]
    P += [scale(-Q(1,2),tangent(TARGET))]*2
    z=[Q(q) for q,m in zip(c['normal_components'],PAT) for _ in range(m)]+[Q(0)]*2
    v=[tuple(Q(rng.randrange(-13,14)) for _ in range(3)) for i in range(9)];v.append(tuple(-sum(c) for c in zip(*v)))
    b1=beta(P,[-k*r[1] for k,r in zip(z,v)],rng,False)
    b2=beta(P,[-normaldot(r,r)/Q(2) for r in v],rng,True)
    return P,z,v,b1,b2
def coordinates(c,rho,u,t=Q(1),zreg=None):
    # tau^3 times the regulator gives exact agreement through degree two.
    P,z,v,b1,b2=u;d=t**3 if zreg is None else zreg
    g=(rho[0],rho[2],rho[3]+Q(2,3)*rho[1])
    out=[]
    for i,(x,k,r,b,c2) in enumerate(zip(P,z,v,b1,b2)):
        y=add(scale(t*d,b),scale(d*d,c2));y=add(y,scale(int(i==8)-int(i==9),g))
        nn=add((t*k,0,0),scale(d,r));out.append(x+y+nn)
    assert all(mass(v)==0 for v in out) and not any(map(sum,zip(*out)))
    return out
def show(v):return [[str(x) for x in row] for row in v]
def run(save):
    f=hc.HERE/'rank-three-quadratic-centers.json';src=json.loads(f.read_bytes());rng=Random(771843);out=[];least=None;count=0
    I=[i for i in range(512) if 2<=i.bit_count()<=8]
    for c in src['centers']:
        for trial in range(300):
            rec=prepare(c,rng);local=[]
            for rho in RHO:
                K=coordinates(c,rho,rec);masses=[mass(v) for i,v in enumerate(subvecs(K[:-1])) if i in I]
                if rank(K)!=9 or not all(masses):break
                local.append(min(map(abs,masses)))
            if len(local)==2:break
        else:raise ValueError('no regular curve '+str(c['color_pair']))
        p,z,v,b1,b2=rec;out.append(dict(pair=c['color_pair'],normal_velocities=show(v),beta_cross=show(b1),beta_square=show(b2),least_absolute_nontrivial_masses=list(map(str,local)),trial=trial))
        count+=len(I)*2;least=min(local+[least] if least is not None else local)
    result=dict(centers_sha256=sha256(f.read_bytes()).hexdigest(),ordinary_parameter='1',rank_everywhere_tested=9,independent_subsets_per_site=len(I),total_mass_checks=count,minimum_absolute_mass=str(least),curves=out)
    if save:(hc.HERE/'rank-three-ordinary-curves.json').write_text(json.dumps(result,indent=2)+'\n',encoding='ascii')
    print('curves',len(out),'recoil charts',2,'full-rank ordinary sites',2*len(out),'checked masses',count,'least absolute',least,'attempts',[x['trial'] for x in out],flush=True)
if __name__=='__main__':run('--save' in sys.argv)

