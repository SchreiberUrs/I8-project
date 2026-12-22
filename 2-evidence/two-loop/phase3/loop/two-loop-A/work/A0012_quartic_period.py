"""Full normalized projective residue for a physical r=0 endpoint theta word.
One integration groups scalar monomials into Route-U marked R_D; a separate
one sets a+b=1 and performs both remaining beta integrals without that recurrence.
"""
from A0012_quartic_polynomial import *
from itertools import product
from A0012_schwinger import mark_scalar,rising
from A0004_vacuum import half_gamma
def gh(z):
    z=Q(z);assert z.denominator==2
    return half_gamma(int(z-Q(1,2)))
@cache
def beta_mark(D,A,B,C):
    assert A+B+C==D+1
    v=Q(0);d=Q(D,2)+1
    for k in (0,1):
        e=C+k-d
        v+=gh(-e)*gh(A+e)*gh(B+e+1-k)/gh(d)
    return v/(2*factorial(A-1)*factorial(B-1)*factorial(C-1))
def mean_dictionary(states,d=12):
    keys=sorted(simplex(5,d),key=sum);zero=(0,)*5
    hh={zero:1}
    for v in states:
        out={}
        for n in keys:
            s=hh.get(n,0)
            for j,a in enumerate(n):
                if a and v[j]:s+=v[j]*out.get(n[:j]+(a-1,)+n[j+1:],0)
            if s:out[n]=s
        hh=out
    return {n:Q(k*prod(factorial(a) for a in n),rising(len(states),sum(n))) for n,k in hh.items()}
def run(id):
    from collections import defaultdict
    meta=json.loads((TRACK/f'work/A0012-quartic-poly-{id}.json').read_bytes())
    data=gzip.decompress((TRACK/f'work/A0012-quartic-poly-{id}.json.gz').read_bytes())
    assert hashlib.sha256(data).hexdigest()==meta['coefficient_sha256']
    z={tuple(k):tuple(map(int,v)) for k,v in json.loads(data)}
    hs=inputs(*meta['cnf'])[0];pair=meta['pair'];order=meta['path']
    H=add(*(hs[i][:5] for i in pair));Ps=[(0,)*5]
    for i in order:Ps.append(add(Ps[-1],hs[i][:5]))
    assert len(Ps)==9 and Ps[-1]==scale(-1,H)
    M=mean_dictionary(Ps);mom=defaultdict(Q)
    start=perf_counter()
    for powers,row in z.items():
        for u in product(*(range(n+1) for n in powers)):
            rest=tuple(a-b for a,b in zip(powers,u));r,g=sum(u),sum(rest)
            mult=prod(comb(n,k)*x**k for n,k,x in zip(powers,u,H))
            if not mult:continue
            v=sum(c*(H[j]*M.get(rest,0)/Q(r+2)+M.get(rest[:j]+(rest[j]+1,)+rest[j+1:],0)/Q(r+1)) for j,c in enumerate(row) if c)
            if v:mom[r,g]+=mult*v
    scalar=defaultdict(Q)
    for (r,g),c in mom.items():
        if not c:continue
        D=11+2*(r+g+1)
        for l in range(g+1):
            v=(r+l,1+r+g-l,1+g)
            A,B,C=tuple(s+t for s,t in zip((1,2,9),v))
            scalar[D,A,B,C]+=(-1)**g*comb(g,l)*c*prod(rising(s,t) for s,t in zip((1,2,9),v))
    rows=[];s=t=Q(0)
    for (D,A,B,C),c in sorted(scalar.items()):
        if not c:continue
        a=mark_scalar(D,(A,B,C),0);b=beta_mark(D,A,B,C)
        assert a==b,(D,A,B,C,a,b)
        s+=c*a;t+=c*b
        rows.append([D,A,B,C,str(c),str(a)])
    assert s==t
    return dict(id=id,route_U_coefficient=str(s),independent_beta=str(t),scalar_keys=len(rows),
        nonzero_marked_scalar_keys=sum(row[-1]!='0' for row in rows),moment_pairs=sum(bool(x) for x in mom.values()),
        records=rows,dirichlet_nonzero=len(M),seconds=perf_counter()-start,
        convention='coefficient of pi/epsilon of the marked scalar functional, before multiplying the strict Ward epsilon, signed action factors, 1/12, source weight and gauge/fermion units')
if __name__=='__main__':print(json.dumps(run(int(sys.argv[1]) if len(sys.argv)>1 else 0),indent=2))

