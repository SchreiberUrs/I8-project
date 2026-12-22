"""The two-form-line sunset periods and exact metric data for its two physical Maxwell cubic ends."""
import argparse
from io import BytesIO
from itertools import combinations
from fractions import Fraction as F
from math import factorial as fac,lcm
from functools import cache
from struct import Struct
from B21_common import WORK,controls,record,timing,perf_counter,sha256,json
from B21_fp_periods import PAIRS,dirichlet,tensors as oldt
from B21_three_periods import DUAL,dot
from B21_hessian import base,HS,subsets,Z
from B21_pair_solve import OUT as TREES
from B21_cartesian_check import read_chosen
from B21_mixed_inputs import integer,matrix
from B21_spin_inputs import rows
from B21_kernels import save
from flint import fmpq

OUT=WORK/'B21-HCC-inputs.bin.gz'
def K(i,j):return ([(1,(i,))] if i==j else [])+[(-1,(i,j))]
@cache
def one(L,a,b):
    r=tuple(v for i,v in enumerate(L) if i not in (a,b))
    return -sum(z*dirichlet(v+r) for z,v in K(L[a],L[b]))/(4*fac(9))
@cache
def two(L,s):
    (a,b),(c,d)=PAIRS[s]
    return sum(x*y*dirichlet(ka+kb) for x,ka in K(L[a],L[b]) for y,kb in K(L[c],L[d]))/(8*fac(10))
@cache
def stencil(L,ax):
    out=[];double=F()
    for a,b in combinations(range(len(ax)),2):
        if ax[a]==ax[b]==4:out.append((one(L,a,b),tuple(t for i,t in enumerate(ax) if i not in (a,b))))
    if len(ax)==4:
        for s,pp in enumerate(PAIRS):
            for (a,b),(c,d) in [pp,pp[::-1]]:
                if ax[a]!=4 or ax[b]!=4 or DUAL[ax[c]]!=ax[d]:continue
                double+=two(L,s)
                nt=F(1,2) if ax[c] in (4,9) else int(ax[c]==10)
                if nt:double+=nt*sum((1 if i==s else -1)*two(L,i)/2 for i in range(3))
    return out,double
def tensor(L,ax,p):
    from math import prod
    z,v=stencil(L,ax)
    return sum((c*prod(p[i] for i in t) for c,t in z),F()),v
def massval(t,s):return s**9*(t[0]+s*t[1])
def main(verify):
    controls();t=perf_counter();s=json.loads((WORK/'B21-site.json').read_bytes());bg=base();U=bg.inv
    h={};tree=read_chosen(TREES,[1]*256,{2*m for m in range(128)})
    for m in range(128):
        d,r=tree[2*m];a=Z+Z
        for i,(j,k) in enumerate(HS):a[j,k]=a[k,j]=fmpq(r[0].get(i,0),d)
        h[m]=a
    UH={m:sum((U[v]*h[m^v] for v in subsets(m) if U[v] and h[m^v]),start=Z) for m in range(128)}
    dU={m:-sum((UH[v]*U[m^v] for v in subsets(m) if UH[v] and U[m^v]),start=Z) for m in range(128)}
    buf=BytesIO()
    for m in range(128):matrix(buf,rows(U[m]));matrix(buf,rows(dU[m]))
    L=(0,0,1,1);S=(0,0,1,2);T=(0,0,1,0);p=(2,3,0,5,0,-4,1,0,11,0,0);mass=dot(p,p);allkeys=[];tests=0
    for i,a in enumerate(HS):
        for j,b in enumerate(HS):
            z=(*a,*b)
            if z.count(4)-z.count(9)!=2 or z.count(2)!=z.count(7):continue
            x=tensor(L,z,p);y=tensor(S,z,p);u=tensor(T,z,p);v=tensor((0,0,1),z[:3],p)
            assert y==oldt(z,p)
            assert massval(x,mass)+massval(y,mass)+massval(u,mass)==p[z[-1]]*massval(v,mass)
            tests+=1
            if x!=(0,0):allkeys.append((i,j,z))
    for a,b in HS:
        for side in (0,1):
            assert not sum(massval(tensor(L,((a,b,i,DUAL[i]) if side else (i,DUAL[i],a,b)),p),mass) for i in range(11))
    assert len({(i,j) for i,j,z in allkeys})==len(allkeys) and allkeys
    I=Struct('<i');buf.write(I.pack(len(allkeys)))
    for i,j,z in allkeys:buf.write(I.pack(i));buf.write(I.pack(j))
    pp=s['momenta'];mass_by=[]
    for m in range(128):
        mom=tuple(sum(pp[t][k] for t in range(9) if t>=7 or m>>t&1) for k in range(11))
        mass=dot(mom,mom);V=[massval(tensor(L,z,mom),mass) for i,j,z in allkeys];den=lcm(*(a.denominator for a in V));integer(buf,den)
        for a in V:integer(buf,int(a*den))
        mass_by.append(mass)
    raw=buf.getvalue();save(OUT,raw,verify)
    res=dict(raw_sha256=sha256(raw).hexdigest(),projected_symmetric_momentum_pairs=len(allkeys),transfer_identity_checks=tests,
        both_form_pinch_checks=len(HS)*2,masses_by_paired_boson_mask=mass_by,
        definition='Proper-time Dirichlet moments for k,k,l,l on the three free lines. The opposite line momentum is p-k-l. At every projected monomial the stable four-rank k,k,l,h period and the distinct k,k,l,k period give their sum with k,k,l,l equal to p times the rank-three period. Both form propagator pinches vanish. U and its two-spinor derivative -U H_pair U are obtained from the solved metric perturbiner.')
    print(record('HCC-inputs',res,verify),tests,len(allkeys),flush=True);timing('HCC-inputs',dict(wall_seconds=perf_counter()-t),verify)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)

