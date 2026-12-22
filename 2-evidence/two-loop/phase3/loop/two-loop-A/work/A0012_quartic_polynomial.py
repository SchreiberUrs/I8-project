"""Interpolate the exact isotropic long-path polynomial of a 12-edge strict endpoint.
N(k,q)=sum k_j R_j(q): only five independent plus components occur at r=0.
"""
from A0012_quartic_endpoint import *
from math import comb,factorial
from fractions import Fraction
import gzip,hashlib
def simplex(n,d):
    if n==0:
        yield ();return
    for x in range(d+1):
        for v in simplex(n-1,d-x):yield (x,*v)
def setup(path,pair,cnf):
    hs,pol,ferm,S=raw_fields(1,*cnf);T=[[terminal(pair,i,j,*cnf) for j in range(5)] for i in range(5)]
    cols=sorted(set(int(k) for row in T for t in row for k in t.indices))
    tensor=[[zm(t[:,cols]) for t in row] for row in T]
    H=add(*(hs[i] for i in pair))
    plans=[];shift=ZERO;spin=True
    for i in path:
        nxt=add(shift,hs[i])
        if i in ferm:
            base=scale(-1,nxt) if spin else shift;sgn=-1 if spin else 1
            def factor(v):return (dC(v).T@S[i]).tocsr() if spin else (dC(v).T@S[i]).T.tocsr()
            J=[factor(base)]+[sgn*factor(unit(11,j)) for j in range(5)]
            spin=not spin
        elif spin:J=[S[i]]
        else:J=[rawCS(pol[i],v,hs[i]) for v in (shift,*[unit(11,j) for j in range(5)])]
        plans.append(J)
        if spin:plans.append([rawN(nxt)]+[rawN(unit(11,j)) for j in range(5)])
        else:plans.append([free()[0]])
        shift=nxt
    assert not spin and shift==scale(-1,H)
    start=[rawN(unit(11,i))[:,cols] for i in range(5)]
    def linear(q,ops):
        m=ops[0]
        for v,t in zip(q,ops[1:]):
            if v:m=m+int(v)*t
        return m
    def evaluate(q):
        m=zm(sum((v*t for v,t in zip(q,start) if v),csr_matrix(start[0].shape,dtype=np.int64)))
        if not m:return (0,)*5
        for op in plans:
            z=linear(q,op)
            # Prefer one integer-limb product for small vertex entries.
            m=zmul(zm(z),m)
            if not m:return (0,)*5
        return tuple(sum((q[j]-H[j])*zpair(m,t) for j,t in enumerate(row) if q[j]!=H[j]) for row in tensor)
    return evaluate
def differences(vals,points,d):
    nums=dict(vals)
    for j in range(5):
        for v in sorted(points,key=lambda x:-x[j]):
            if not v[j]:continue
            n=v[j];row=[0]*5
            for i in range(n+1):
                key=v[:j]+(i,)+v[j+1:];k=(-1)**(n-i)*comb(n,i)
                for a,x in enumerate(nums[key]):row[a]+=k*x
            nums[v]=tuple(row)
    return nums
def powers(newton,d):
    # Simultaneous conversion of each coordinate with a single common d!.
    # The exact power polynomial has integral coefficients since its factors
    # are integer matrices affine in q. Divide after every univariate transform.
    z=dict(newton)
    for j in range(5):
        out={};den=factorial(d);co=[(den,)]
        for n in range(1,d+1):
            p=co[-1];a=[0]*(n+1)
            for k,x in enumerate(p):a[k]-=(n-1)*x;a[k+1]+=x
            assert all(x%n==0 for x in a);co.append(tuple(x//n for x in a))
        for v,row in z.items():
            if not any(row):continue
            for k,c in enumerate(co[v[j]]):
                if not c:continue
                key=v[:j]+(k,)+v[j+1:];a=out.setdefault(key,[0]*5)
                for t,x in enumerate(row):a[t]+=x*c
        z={k:tuple(x//den for x in v) for k,v in out.items() if any(v)}
        assert all(x%den==0 for v in out.values() for x in v)
    return z
def main():
    piv=json.loads((TRACK/'work/A0012-quartic-endpoint.json').read_bytes())
    id=int(sys.argv[1]) if len(sys.argv)>1 else 0
    rec=piv['pivots'][id];path=tuple(rec['order']);pair=tuple(rec['pair']);cnf=tuple(piv['cnf'])
    d=11;start=perf_counter();ev=setup(path,pair,cnf);points=list(simplex(5,d));vals={}
    for j,p in enumerate(points):
        if j%32==0 and any((r/name).exists() for r in (TRACK,TRACK.parent) for name in ('STOP','PAUSE')):raise SystemExit('control file')
        vals[p]=ev(p)
    sample_time=perf_counter()-start
    z=powers(differences(vals,points,d),d)
    def rebuilt(p):return tuple(sum(row[a]*prod(x**n for x,n in zip(p,e)) for e,row in z.items()) for a in range(5))
    for p in ((1,3,-2,1,2),(3,1,4,-3,1),(7,5,3,2,-3)):
        assert rebuilt(p)==ev(p)
        full=p+(0,)*6;hs=inputs(*cnf)[0];H=add(*(hs[i] for i in pair))
        assert tuple(sum(x*y for x,y in zip(t,rebuilt(p))) for t in (full,H))==value(path,pair,full,cnf)
    raw=json.dumps([[e,list(map(str,row))] for e,row in sorted(z.items())],separators=(',',':')).encode()
    (TRACK/f'work/A0012-quartic-poly-{id}.json.gz').write_bytes(gzip.compress(raw,mtime=0))
    print(json.dumps(dict(id=id,path=path,pair=pair,cnf=cnf,degree_bound=d,grid_points=len(points),
        nonzero_samples=sum(any(v) for v in vals.values()),monomial_vectors=len(z),nonzero_scalar_terms=sum(sum(bool(n) for n in v) for v in z.values()),
        maximum_degree=max(map(sum,z)),coefficient_sha256=hashlib.sha256(raw).hexdigest(),
        sample_seconds=sample_time,elapsed_seconds=perf_counter()-start,independent_Q_evaluations=3),indent=2))
if __name__=='__main__':main()

