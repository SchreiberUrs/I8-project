"""Dimension of the full fixed-spinor locus and of its pair-curvature linear tests on the actual eight hard slots."""
from collections import Counter
from functools import reduce
from hashlib import sha256
from itertools import combinations,product
from math import prod
from pathlib import Path
from time import perf_counter
import json
from B10_protected_tensor import W,geom,quotient,det,sg
from B8_nine_plane_d9 import fmpz_mat
from flint import nmod_mat
def compositions(d,k):
    if d==1:return [(k,)]
    return [(j,)+v for j in range(k+1) for v in compositions(d-1,k-j)]
def evaluations(H):
    units=[tuple(int(i==j) for j in range(4)) for i in range(4)]
    axes=[[j for j in range(4) if j!=next(i for i,z in enumerate(h) if z)] for h in H]
    pol=[{(0,0,0,0):1}]
    for h,ids in zip(H,axes):
        pivot=next(i for i,x in enumerate(h) if x)
        new=[]
        for P in pol:
            for j in ids:
                T={}
                for m,c in P.items():
                    for i,t in ((j,1),(pivot,-h[j])):
                        if t:
                            k=tuple(a+b for a,b in zip(m,units[i]));T[k]=T.get(k,0)+t*c
                new.append({k:v for k,v in T.items() if v})
        pol=new
    mons=compositions(4,8)
    mat=[[v.get(m,0) for m in mons] for v in pol]
    cuts=[]
    for h,n in Counter(H).items():
        cuts.append([prod(a**i for a,i in zip(h,m)) for m in mons])
        if n==2:
            for j in axes[H.index(h)]:
                cuts.append([m[j]*prod(a**(i-int(k==j)) for k,(a,i) in enumerate(zip(h,m))) if m[j] else 0 for m in mons])
    A=fmpz_mat(cuts);assert A.rank()==len(cuts)
    # Every coordinate polynomial is zero at each centre, to order >= its multiplicity.
    T=fmpz_mat(mat);assert not any((T*A.transpose()).entries())
    p=1009;red,r=nmod_mat(mat,p).transpose().rref()
    I=[next(j for j in range(red.ncols()) if red[i,j]) for i in range(r)]
    S=[mat[i] for i in I];red2,r2=nmod_mat(S,p).rref()
    J=[next(j for j in range(red2.ncols()) if red2[i,j]) for i in range(r2)]
    minor=int(fmpz_mat([[line[j] for j in J] for line in S]).det())
    assert minor and r+r2==2*r and r+len(cuts)==len(mons)
    return dict(generic_span=r,all_degree_eight_monomials=len(mons),point_constraints=len(cuts),row_indices=I,monomial_indices=J,
        integer_minor=str(minor),nonzero_residues={str(k):minor%k for k in (1009,1013)}),axes,units
def equations(H,axes,U):
    P=[3**i for i in range(7,-1,-1)];out=[]
    for i,j in combinations(range(8),2):
        local={a*P[i]+b*P[j]:det(H[i],U[k],H[j],U[l]) for a,k in enumerate(axes[i]) for b,l in enumerate(axes[j])}
        terms={k:v for k,v in local.items() if v}
        if not terms:continue
        positions=[P[k] for k in range(8) if k not in (i,j)]
        for t in product(range(3),repeat=6):
            shift=sum(a*b for a,b in zip(t,positions))
            out.append({shift+k:z for k,z in terms.items()})
    return out,P
def kernel(rows,N,p):
    ids=list(range(N));sign=[1]*N
    def find(a):
        if ids[a]!=a:
            q,t=find(ids[a]);sign[a]*=t;ids[a]=q
        return ids[a],sign[a]
    pending=[]
    for row in rows:
        if len(row)!=2 or any(abs(c)!=1 for c in row.values()):
            pending.append(row);continue
        (a,c),(b,d)=row.items();i,ii=find(a);j,jj=find(b);h=-c*d*ii*jj
        if i==j:assert h==1
        else:
            if i<j:i,j=j,i
            ids[i]=j;sign[i]=h
    roots=sorted({find(i)[0] for i in range(N)});compact={x:i for i,x in enumerate(roots)}
    todo=[]
    for v in pending:
        rec={}
        for c,t in v.items():
            j,s=find(c);k=compact[j];rec[k]=rec.get(k,0)+s*t
        rec={k:t%p for k,t in rec.items() if t%p}
        if rec:todo.append(rec)
    basis={}
    for rr in sorted(todo,key=len):
        while rr:
            i=min(rr)
            if i not in basis:
                f=pow(rr[i],-1,p);basis[i]={a:t*f%p for a,t in rr.items()};break
            v=rr[i]
            for a,t in basis[i].items():
                z=(rr.get(a,0)-t*v)%p
                if z:rr[a]=z
                elif a in rr:del rr[a]
    return dict(binomial_classes=len(roots),remaining_sparse_rows=len(todo),modular_pivots=len(basis),
        kernel_ceiling=len(roots)-len(basis),prime=p,pivot_sha256=sha256(','.join(map(str,sorted(basis))).encode()).hexdigest())
def main():
    start=perf_counter();H,_,_=geom();gen,axes,U=evaluations(H);rows,P=equations(H,axes,U)
    alt_extra=sum(3 for n in Counter(H).values() if n==2)
    result={}
    for tag in ('ordered','Bose_equal_hard_momenta'):
        if tag!='ordered':
            for x in product(range(3),repeat=8):
                s=sum(i*j for i,j in zip(x,P))
                for i,j in ((0,1),(2,3)):
                    if x[i]<x[j]:
                        t=s+(x[j]-x[i])*(P[i]-P[j])
                        rows.append({s:1,t:-1})
        cert=[kernel(rows,3**8,p) for p in (1009,1013)]
        lower=gen['generic_span']+int(tag=='ordered')*alt_extra
        assert cert[0]['kernel_ceiling']==cert[1]['kernel_ceiling'] and cert[0]['kernel_ceiling']>=lower
        result[tag]=dict(geometric_span=lower,unconstrained_dimension=3**8 if tag=='ordered' else 6**2*3**4,
            pair_ideal_plus_imposed_symmetries=cert)
        print(tag,lower,[r['kernel_ceiling'] for r in cert],cert[0]['binomial_classes'],round(perf_counter()-start,2),flush=True)
    dst=W/'B10-protected-span.json';src=(Path(__file__),W/'B10-protected-tensor.json',W/'B10_killing_recheck.py')
    dst.write_text(json.dumps(dict(common_line_polynomial=gen,dimensions=result,
       inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print('ceilings',result['ordered']['geometric_span'],sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()

