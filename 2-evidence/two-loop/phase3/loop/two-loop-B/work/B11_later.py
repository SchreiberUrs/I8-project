"""Characteristic-zero reconstruction of a genuine later-block degree-ten row and its hook value."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import gcd,lcm
from pathlib import Path
import json
from B11_hook_exact import W,qt,fmpz_mat,fmpq_mat,append_basis,digest
from B11_fibre import masks_for,weight,add,mod
from B11_rotation import sgn,VAC
PRIOR=((0,0,0),(1,1,0),(2,2,0),(3,1,0),(4,0,0))
LATER=((3,2,1),(3,3,0),(4,1,1),(4,2,2),(4,4,0))
OTHER=((2,0,0),(4,2,0),(2,1,1),(4,3,1),(2,2,2),(3,3,2),(4,4,2),(4,3,3),(4,4,4))
WT=(2,0,-2)
ROOTS=(((1,0,1),(3,4,-1)),((2,1,1),(4,5,-1)),((5,2,1),))
ALPHA=((1,-1,0),(0,1,-1),(0,0,2))
def move(m,a,b):
    x,y=1<<a,1<<b
    if m&x or not m&y:return None
    k=m^y
    return k|x,sgn(y,k)*sgn(x,k)
def fourier(m):
    w=(1<<24)-1;v=1
    for i in range(23,-1,-1):
        if m>>i&1:
            h,a=divmod(i,4);j=1<<(4*((h+3)%6)+(a^1))
            w^=j;v*=sgn(j,w)*(1 if h<3 else -1)*(1 if a%2==0 else -1)
    return w,v
@cache
def parity(m):
    n,v=fourier(m);w=0
    v*=fourier(VAC)[1]
    for i in range(24):
        if n>>i&1:
            j=1<<(i^2);v*=sgn(w,j);w|=j
    return w,v
@cache
def mask_groups(occ):
    d=defaultdict(list)
    for m in masks_for(occ):d[weight(m)].append(m)
    return d
@cache
def head(n,nu,sgn_parity):
    k=(n-4)//4;ms=mask_groups((k+2,k+2,k,k))[nu];rows=defaultdict(dict)
    if not ms:return []
    ops=[[(4*h+s,4*h+s+1,1) for h in range(6)] for s in range(3)]
    ops.extend([[(4*b+s,4*a+s,k) for a,b,k in root for s in range(4)] for root in ROOTS])
    for j,m in enumerate(ms):
        for i,op in enumerate(ops):
            for a,b,s in op:
                z=move(m,a,b)
                if z:add(rows[i,z[0]],j,s*z[1])
        if n==12:
            t,s=parity(m);add(rows[6,t],j,s);add(rows[6,m],j,-sgn_parity)
    M=fmpz_mat([[v.get(j,0) for j in range(len(ms))] for v in rows.values()]) if rows else fmpz_mat(0,len(ms))
    ker,d=M.nullspace();out=[]
    for c in range(d):
        vec=[int(ker[i,c]) for i in range(len(ms))];g=gcd(*vec)
        out.append({m:a//g for m,a in zip(ms,vec) if a})
    return out
def valid(nu,wt):
    ss=sorted(map(abs,wt),reverse=True)
    return all(sum(ss[:i])<=sum(nu[:i]) for i in (1,2,3)) and not (sum(nu)-sum(wt))%2
def tensor_lower(v,j):
    out={}
    for key,c in v.items():
        for t,m in enumerate(key):
            for a,b,s in ROOTS[j]:
                z=move(m,a,b)
                if z:add(out,key[:t]+(z[0],)+key[t+1:],c*s*z[1])
    return out
@cache
def word_list(nu,wt):
    if not valid(nu,wt):return []
    if wt==nu:
        key=tuple((1<<sum(i>j for i in nu))-1 for j in range(nu[0]))
        return [((),{key:1})]
    piv={};out=[]
    for j,alpha in enumerate(ALPHA):
        pre=tuple(x+y for x,y in zip(wt,alpha))
        for word,t in word_list(nu,pre):
            v=tensor_lower(t,j)
            if append_basis(piv,v):out.append((word+(j,),v))
    return out
def lower(v,j):
    out={}
    for m,c in v.items():
        for a,b,s in ROOTS[j]:
            for f in range(4):
                z=move(m,4*a+f,4*b+f)
                if z:add(out,z[0],c*s*z[1])
    return out
def getcols(n,nu,par):
    words=word_list(nu,WT)
    if not words:return []
    out=[]
    for a in head(n,nu,par):
        tab={():a}
        def get(w):
            if w not in tab:tab[w]=lower(get(w[:-1]),w[-1])
            return tab[w]
        out.extend(get(w) for w,_ in words)
    return out
def project(n,raw):
    k=(n-4)//4
    ms=mask_groups((k+2,k+2,k,k))[WT]
    cols=[];nuisance=[];nprior=0
    for labels in (PRIOR,LATER):
        for nu in labels:
            cols.extend(getcols(n,nu,1))
            if n==12:nuisance.extend(getcols(n,nu,-1))
        if labels==PRIOR:nprior=len(cols)
    for nu in OTHER:
        nuisance.extend(getcols(n,nu,1))
        if n==12:nuisance.extend(getcols(n,nu,-1))
    mats=[[v.get(m,0) for m in ms] for v in cols]
    B=fmpz_mat(mats)
    if nuisance:
        K=fmpz_mat([[v.get(m,0) for m in ms] for v in nuisance])
        assert B*K.transpose()==fmpz_mat(B.nrows(),K.nrows())
    G=B*B.transpose();assert G.rank()==len(cols)
    phi=qt([[raw.get(m,0)] for m in ms])
    coeff=fmpq_mat(G).solve(fmpq_mat(B)*phi)
    T=fmpq_mat(B.transpose())*coeff
    return {m:Q(str(T[i,0])) for i,m in enumerate(ms) if T[i,0]},cols[:nprior],len(cols),len(nuisance)
def delivery(v):
    out={}
    for m,c in v.items():
        for h in range(3):
            for a,b,s in ((0,1,1),(1,0,-1)):
                i=1<<(4*h+a);j=1<<(4*(h+3)+b)
                if m.bit_count()==8 and not m&(i|j):
                    add(out,m|i|j,s*c*sgn(j,m)*sgn(i,m|j))
                i<<=2;j<<=2
                if m.bit_count()==12 and m&i and m&j:
                    add(out,m^i^j,s*c*sgn(i,m^i)*sgn(j,m^i^j))
    return out
def main():
    src=W/'B11-hook-components.json'
    rows=json.loads(src.read_bytes())['exact_components']
    tt={};prior=[v for nu in PRIOR for v in getcols(4,nu,1)];record={4:dict(prior_zero_outputs=len(prior))}
    for n in (8,12):
        k=(n-4)//4;key=str((k+2,k+2,k,k))
        raw={int(m):Q(z) for m,z in rows[key]['values'].items()}
        v,p,dim,other=project(n,raw);tt.update(v);prior.extend(p)
        record[n]=dict(T_vectors=dim,orthogonal_excluded_vectors=other,projected_nonzeros=len(v),prior=len(p))
    allv=delivery(tt);bs=list(map(delivery,prior))
    keys=sorted(set(allv).union(*(b.keys() for b in bs)))
    mat=qt([[v.get(m,0) for m in keys] for v in bs])
    obs=qt([[allv.get(m,0) for m in keys]])
    assert mat.rank()==5 and len(bs)==6
    best=None
    for n in (1,2,3):
        for ix in combinations(range(len(keys)),n):
            S=fmpz_mat([[int(mat[r,j]) for j in ix] for r in range(len(bs))]);null,d=S.nullspace()
            if d!=1:continue
            v=[int(null[i,0]) for i in range(n)];g=gcd(*v);v=[a//g for a in v]
            q=sum(z*allv.get(keys[i],0) for z,i in zip(v,ix))
            if q:
                best=([keys[i] for i in ix],v,q);break
        if best:break
    if best is None:
        rr,rank=mat.rref();pivs=[next(j for j in range(len(keys)) if rr[i,j]) for i in range(rank)]
        for k in sorted(set(range(len(keys)))-set(pivs)):
            ix=pivs+[k];s=qt([[mat[r,j] for j in ix] for r in range(len(bs))])
            N=fmpz_mat([[int(s[i,j]) for j in range(len(ix))] for i in range(len(bs))]);K,d=N.nullspace();assert d==1
            v=[int(K[j,0]) for j in range(len(ix))];g=gcd(*v);v=[a//g for a in v]
            q=sum(c*allv.get(keys[i],0) for c,i in zip(v,ix))
            if q:best=([keys[i] for i in ix],v,q);break
    mk,val,q=best
    assert all(sum(a*b.get(m,0) for m,a in zip(mk,val))==0 for b in bs)
    aug=qt([[d.get(m,0) for m in keys] for d in [*bs,allv]]);assert aug.rank()==6
    a=W.parents[2]/'work/note9-check/results/phi_hook_6_89801_later_0_deg10.json'
    ref=next(r for r in json.loads(a.read_bytes()) if r['wt']==list(WT))
    count=sum(bool(mod(x,1009)) for x in allv.values());assert count==ref['out_terms']==38
    out=W/'B11-later-exact.json';inputs=[Path(__file__),W/'B11_hook_exact.py',W/'B11_fibre.py',src,a]
    out.write_text(json.dumps(dict(seed=89801,column=0,output_degree=10,GL3_weight=WT,degrees=record,prior_rows=len(bs),
        rational_prior_rank=5,rational_augmented_rank=6,output_nonzero_mod1009=count,witness_masks=mk,witness_coefficients=val,
        individual_output_values=[str(allv.get(m,0)) for m in mk],exact_row_value=str(q),row_residues={str(p):mod(q,p) for p in (1009,1013,65537)},
        inputs={f.name:digest(f) for f in inputs}),indent=2)+'\n',encoding='utf-8')
    print('later',record,mk,val,mod(q,1009),digest(out),flush=True)
if __name__=='__main__':main()
