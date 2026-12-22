"""Reconstruct three physical inverse-symbol Taylor coefficients from finite rational Fourier inverses."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from time import perf_counter
import json
from B10_neutral_fixture import (W,fixture,operator,apply,ch,ff,boson,pmat,rawN,slash,fm,dot,pack,combine,np)

def poly_mul(a,b):
    p=[Q()]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):p[i+j]+=x*y
    return p
def series(a,x):
    return sum(c*x**j for j,c in enumerate(a))
def interpolate(xs,ys):
    out=[Q()]*len(xs);base=[Q(1)]
    divided=list(ys)
    for k,x in enumerate(xs):
        for j,t in enumerate(base):out[j]+=divided[0]*t
        base=poly_mul(base,[-x,1])
        divided=[(divided[i+1]-divided[i])/(xs[i+k+1]-xs[i]) for i in range(len(divided)-1)]
    return out

def finite(spec,group,component,hs,F,r,k,den0):
    dim={'FP':32,'RS':352,'boson':231}[spec]
    seed=np.array([((j*47+j*j*3)%17)-8 for j in range(dim)],dtype=object)
    base=tuple(r*a for a in k)
    cur={(): (seed,Q(1))}
    for n in range(1,len(group)+1):
        for I in combinations(group,n):
            q=tuple(a+sum(hs[i][j] for i in I) for j,a in enumerate(base))
            den=den0*r*r+2*sum(dot(base,hs[i]) for i in I)
            terms=[]
            for i in I:
                strip=tuple(j for j in I if i!=j)
                v,w=cur[strip]
                if not w:continue
                if spec=='boson':
                    incoming=tuple(x-y for x,y in zip(q,hs[i]))
                    M=boson(F[i],incoming)+ch(boson(F[i],hs[i]));w/=18
                else:M=fm(F[i]) if spec=='FP' else pmat(F[i])
                terms.append((apply(operator(M),v),w))
            if spec=='boson':
                for i,j in combinations(I,2):
                    v,w=cur[tuple(a for a in I if a not in (i,j))]
                    if w:terms.append((apply(operator(ff(F[i],F[j])),v),w/9))
            v,w=combine(terms,dim)
            if w:
                if spec=='RS':v=apply(operator(rawN(q)),v);w/=(-324)
                elif spec=='FP':v=apply(operator(slash(q)),v);w/=(-12)
            cur[I]=pack(v,-w/den)
    v,w=cur[tuple(group)];return int(v[component])*w

def main():
    src=W/'B10-ray-parametrix.json';rec=json.loads(src.read_bytes());hs,F=fixture()
    k=tuple(rec['ray']);kappa=Q(rec['kappa']);L=rec['scale_L']
    info={};t=perf_counter()
    for spec,u in rec['physical_results'].items():
        I=u['sample_subset'];j=u['sample_component'];common=[Q(1)]
        base=2**len(I)-1
        for h in range(1,len(I)+1):
            for J in combinations(I,h):
                common=poly_mul(common,[1,2*L*sum(dot(k,hs[i]) for i in J)])
        # Each insertion has at most two powers of z. Multiplication by all subset denominators
        # therefore leaves degree at most (2^|I|-1)+2|I| for this rational response.
        D=base+2*len(I)
        xs=[];ys=[]
        for r in range(17,17+D+3):
            x=1/(kappa*L*r);q=series(common,x)
            assert q
            xs.append(x);ys.append(q*finite(spec,I,j,hs,F,r,k,kappa))
        top=interpolate(xs[:D+1],ys[:D+1])
        assert all(series(top,x)==y for x,y in zip(xs[-2:],ys[-2:]))
        direct=list(map(Q,u['sample_taylor']))
        cmp=poly_mul(common,direct)[:len(direct)]
        assert cmp==(top+[Q()]*len(cmp))[:len(cmp)],spec
        info[spec]=dict(subset=I,component=j,sample_count=len(xs),extra_holdouts=2,
             numerator_degree=max(i for i,x in enumerate(top) if x),proved_degree_cap=D,
             checked_radial_coefficients=len(cmp),top_taylor_sha256=sha256(str(direct[-1]).encode()).hexdigest())
        print(spec,len(xs),round(perf_counter()-t,2),flush=True)
    out=W/'B10-ray-recheck.json';sources=(Path(__file__),src,W/'B10_neutral_fixture.py')
    out.write_text(json.dumps(dict(results=info,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in sources}),indent=2)+'\n',encoding='utf-8')
    print(sha256(out.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()

