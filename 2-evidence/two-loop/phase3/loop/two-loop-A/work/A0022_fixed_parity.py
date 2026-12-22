"""Fixed external particle parities determine the linearized on-shell SUSY tensor on a generic momentum stratum."""
from functools import cache
from itertools import combinations,product
from math import comb,prod
from hashlib import sha256
from time import perf_counter
import json
import physical_gravitino_cut
from flint import fmpz_mat
from A0013_angular_transfer import controls

def wedge(x,y):
    out={}
    for i,a in x.items():
        for j,b in y.items():
            if i&j:continue
            inv=sum((j%k).bit_count() for k in [1<<h for h in range(i.bit_length()) if i>>h&1])
            out[i|j]=out.get(i|j,0)+(-1)**inv*a*b
    return {k:v for k,v in out.items() if v}
def frame(m):
    ts=tuple(range(1,m))+(-m*(m-1)//2,);assert sum(ts)==0 and all(sum(ts[i] for i in ix) for n in range(1,m) for ix in combinations(range(m),n))
    signs=[(1,)+s for s in product((-1,1),repeat=m-1)]
    return ts,signs
@cache
def columns(m,sign,d):
    ts,_=frame(m);g=[t*s for t,s in zip(ts,sign)];a={1<<i:s for i,s in enumerate(sign)}
    v=[{1<<i:g[-1],1<<(m-1):-g[i]} for i in range(m-2)]
    assert not sum(g[i]*sign[i] for i in range(m))
    rows=[]
    for ix in combinations(v,d-1):
        z=a.copy()
        for y in ix:z=wedge(z,y)
        rows.append(z)
    return rows
def matrix(m,signs,d):
    basis=[sum(1<<i for i in ix) for ix in combinations(range(m),d)]
    vs=[u for s in signs for u in columns(m,s,d)]
    return fmpz_mat([[z.get(b,0) for z in vs] for b in basis])
def triple(m):
    t,sg=frame(m);dist=1 if m==2 else 2;checks=0;gchecks=0;h=sha256()
    def inner(s,v):return sum(k*i*j for k,i,j in zip(t,s,v))
    for n in range(1,dist+2):
        for ch in combinations(sg,n):
            if n==3:
                a,b,c=(inner(x,y) for x,y in combinations(ch,2))
                assert 2*a*b*c==fmpz_mat([[inner(x,y) for x in ch] for y in ch]).det()!=0
                gchecks+=1
            for d in range(1,m):
                M=matrix(m,ch,d);r=M.rank();want=len(ch)*comb(m-2,d-1)
                assert r==want;(h.update(str((n,ch,d,r)).encode()));checks+=1
    # Eight independent oscillator flavours, with one or two distinct opponent signs assigned to each.
    grouped=[sg[i:i+2] for i in range(1,len(sg),2)];assert len(grouped)<=8
    return dict(group_size=m,relative_momenta=t,distinct_sign_subspaces=len(sg),nondegenerate_three_planes=gchecks,
        exterior_rank_tests=checks,rank_digest=h.hexdigest(),opponents_per_flavour=list(map(len,grouped))+[0]*(8-len(grouped)),
        diagonal_Ward_space=2**(8*(m-2)))
def direct(m,deg):
    # Literal product coefficients in every indicated leg-parity subspace, without the sign-orbit argument.
    t,sg=frame(m);s=tuple([1]*m);allrows=[];target=prod(comb(m-2,d-1) for d in deg)
    for d in deg:
        cols=columns(m,s,d);rows=[]
        for ix in combinations(range(m),d):
            b=sum(1<<i for i in ix);v=[col.get(b,0) for col in cols]
            if any(v):rows.append((b,v))
        allrows.append(rows)
    piv={mask:{} for mask in range(1<<m) if mask.bit_count()%2==sum(deg)%2};prime=65537
    for combo in product(*allrows):
        mask=0;v=[1]
        for b,a in combo:mask^=b;v=[u*z%prime for u in v for z in a]
        tab=piv[mask]
        if len(tab)==target:continue
        for j in sorted(tab):
            if v[j]:
                z=v[j];v=[(a-z*b)%prime for a,b in zip(v,tab[j])]
        j=next((i for i,h in enumerate(v) if h),None)
        if j is None:continue
        z=pow(v[j],-1,prime);tab[j]=[x*z%prime for x in v]
        if all(len(rows)==target for rows in piv.values()):break
    got={i:len(a) for i,a in piv.items()};assert set(got.values())=={target}
    return dict(group_size=m,flavour_degrees=deg,coordinate_rank=target,parity_masks_checked=got,nonzero_minor_prime=prime)
def masks(n,a):
    b=n-a;ans={}
    for f in range(0,n+1,2):
        vals=[]
        for e in ((0,) if a==2 or b==2 else (0,1)):
            # A two-leg group has no odd residual states.
            pairs=[(j,f-j) for j in range(a+1) if 0<=f-j<=b and j%2==(0 if a==2 else e) and (f-j)%2==(0 if b==2 else e)]
            if not pairs:break
            j,h=pairs[0];vals.append([list(range(j))+list(range(a,a+h)),[j,h]])
        else:ans[f]=vals
    return ans
def main():
    controls();st=perf_counter();groups=[triple(m) for m in (2,3,4,5)];raw=[]
    for m,deg in [(3,(1,2)),(3,(1,1)),(4,(1,2,2,1)),(4,(2,2,2,2)),(4,(1,2,3,2))]:raw.append(direct(m,deg))
    ar={n:dict(collinear_groups=[a,n-a],fixed_particle_patterns=masks(n,a),
        total_Ward_space=2**(8*n-32)) for n,a in ((4,2),(5,2),(6,2),(7,2),(8,3),(9,4),(10,5))}
    assert all(2 in z['fixed_particle_patterns'] for z in ar.values())
    print(json.dumps(dict(collinear_certificates=groups,direct_parity_projections=raw,arities=ar,seconds=perf_counter()-st,
        scope='Parity-even linearized on-shell SUSY tensors. The masks per count are a union of allowed probes, with arbitrary physical polarizations of the stated parity on every leg; even is H or C, odd is the RS gravitino. The collinear specializations certify generic injectivity, never a singular quantum evaluation.'),indent=2))
if __name__=='__main__':main()
