"""Exact ranks of the one-origin Euler replacement with the pure-stabilizer Levi cup."""
from pathlib import Path
from itertools import combinations
from functools import cache
from collections import defaultdict
from math import gcd
from functools import reduce
import json,sys
from B5_soft_tate_weights import nmod_mat
from flint import fmpz_mat
W=Path(__file__).parent
P=1009
def contents(row,col):
    a=[0]*9
    def visit(k,rv,cv):
        if k==9:
            if not any(rv) and not any(cv):yield tuple(a)
            return
        i,j=divmod(k,3)
        lo=rv[i] if j==2 else 0
        if i==2:lo=max(lo,cv[j])
        for v in range(lo,min(rv[i],cv[j])+1):
            a[k]=v
            r=list(rv);c=list(cv);r[i]-=v;c[j]-=v
            yield from visit(k+1,r,c)
    return visit(0,row,col)
def basis(row,col,p):
    for a in contents(row,col):
        raw=sum(v<<(4*i) for i,v in enumerate(a))
        for ff in combinations([j for j,v in enumerate(a) if v],p):
            yield raw-sum(1<<(4*j) for j in ff),sum(1<<j for j in ff)
def sg(m,k):return -1 if (m% (1<<k)).bit_count()%2 else 1
def add(z,k,v):
    if v:z[k]=z.get(k,0)+v
def clean(z):return {k:v for k,v in z.items() if v}
def lin(z,terms):
    out={}
    for a,t in terms:
        for k,v in t.items():add(out,k,a*v)
    return clean(out)
@cache
def opmon(B,m,kind,a,b):
    r={}
    if kind=='delta':
        pairs=[(i,i) for i in range(9)]
    elif kind in ('B','R'):
        pairs=[(3*a+i,3*b+i) for i in range(3)]
    elif kind=='M':
        pairs=[(3*i+a,3*i+b) for i in range(3)]
    else:raise ValueError(kind)
    for dest,src in pairs:
        if kind in ('B','M'):
            v=(B>>(4*src))&15
            if v:add(r,(B+(1<<(4*dest))-(1<<(4*src)),m),v)
            if m>>src&1:
                rest=m^(1<<src)
                if not rest>>dest&1:add(r,(B,rest|(1<<dest)),sg(m,src)*sg(rest,dest))
        elif m>>src&1:add(r,(B+(1<<(4*dest)),m^(1<<src)),sg(m,src))
    return tuple(clean(r).items())
def op(v,k,a=0,b=0):
    z={}
    for (B,m),c in v.items():
        for key,w in opmon(B,m,k,a,b):add(z,key,c*w)
    return clean(z)
def prim(v):
    g=reduce(gcd,v,0)
    return [int(x)//abs(g) for x in v] if g else [0]*len(v)
def highest(lam,nu,p,dim):
    coords=list(basis(lam,nu+(0,)*(3-len(nu)),p));rows=defaultdict(dict)
    ops=[('delta',0,0),('B',0,1),('B',1,2),('M',0,1),('M',1,2)]
    for i,(B,m) in enumerate(coords):
        for j,(k,a,b) in enumerate(ops):
            for mon,c in opmon(B,m,k,a,b):rows[j,mon][i]=c
    from B6_euler_sparse import nullspace
    vals=nullspace(list(rows.values()),len(coords))
    assert len(vals)==dim,(lam,nu,len(coords),dim,len(vals))
    return [{coords[i]:v for i,v in col.items()} for col in vals],len(coords)

def children(v):
    b=lambda x,i,j:op(x,'B',i,j)
    d={(0,2):v,(1,2):b(v,1,0),(0,1):lin(None,[(-1,b(v,2,1))])}
    d['H12']=lin(None,[(-1,b(d[0,1],1,0))]);d['H23']=lin(None,[(-1,b(d[1,2],2,1))])
    # Only H12,H23 and the three positive roots enter the selected CE weight.
    return d
def swap(v,a):
    if isinstance(a,tuple):return op(v,'R',*a)
    i=0 if a=='H12' else 1
    return lin(None,[(1,op(v,'R',i,i)),(-1,op(v,'R',i+1,i+1))])
def cup(v,pairs,names):
    dv=children(v);out=[]
    for row in pairs:
        pieces=[]
        for j,q in enumerate(row):
            if q:pieces.append((q,swap(dv[names[j//8]],names[j%8])))
        z=lin(None,pieces);assert not op(z,'delta')
        out.append(z)
    return out
def run(N):
    r=json.loads((W/'B6-one-origin-grades.json').read_bytes())
    cc=json.loads((W/'B6-levi-coefficients.json').read_bytes())
    names=[tuple(x) if isinstance(x,list) else x for x in cc['names']]
    out=[];sp=N//3;lam=(sp+1,sp,sp-1)
    for rec in r['grades'][str(N)]:
        nu=tuple(rec['label']);dim=rec['copies'];p=rec['adjacent'][1][0][1]
        V,n=highest(lam,nu,p,dim)
        cols=[cup(v,cc['rows'],names) for v in V]
        keys=sorted({(j,m) for c in cols for j,z in enumerate(c) for m in z})
        R=fmpz_mat([[c[j].get(m,0) for c in cols] for j,m in keys]) if keys else fmpz_mat(0,dim)
        rank=R.rank();cert=[]
        for row in R.tolist():
            if fmpz_mat(cert+[row]).rank()>len(cert):cert.append(row)
            if len(cert)==rank:break
        out.append(dict(nu=nu,degree=p,monomials=n,highest=dim,adjoint_rank=rank,residual=dim-rank,certificate=[[str(x) for x in row] for row in cert]))
        print(N,nu,n,dim,rank,dim-rank,flush=True);opmon.cache_clear()
    from hashlib import sha256
    inputs=[W/'B6-one-origin-grades.json',W/'B6-levi-coefficients.json',W/'B6_euler_sparse.py',Path(__file__)]
    (W/f'B6-one-origin-replacement-{N}.json').write_text(json.dumps(dict(data=out,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in inputs}),indent=1)+'\n')
if __name__=='__main__':
    for n in sys.argv[1:] or ('6','9'):run(int(n))


