"""Exact B5 characters and physical-jet covariant counts; standard library only.
Doubled orthogonal weights avoid half-integers. This counts spaces, not ranks.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import permutations, product
from pathlib import Path
import json, math, time

ROOT = Path(__file__).resolve().parents[1]
RHO = (9,7,5,3,1)
ZERO = (0,)*5
ROOTS = []
for i in range(5):
    a=[0]*5; a[i]=2; ROOTS.append(tuple(a))
    for j in range(i+1,5):
        for s in (-1,1):
            a=[0]*5; a[i]=2; a[j]=2*s; ROOTS.append(tuple(a))

def dot(a,b): return sum(x*y for x,y in zip(a,b))
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def highest(dynkin):
    return tuple(2*sum(dynkin[i:4])+dynkin[4] for i in range(5))
def labels(lam):
    return tuple((lam[i]-lam[i+1])//2 for i in range(4))+(lam[4],)
def dim(lam):
    shifted=add(lam,RHO); ans=Fraction(1)
    for a in ROOTS: ans *= Fraction(dot(shifted,a),dot(RHO,a))
    assert ans.denominator==1
    return int(ans)
def dominant(mu): return tuple(sorted(map(abs,mu),reverse=True))
def below(mu,lam):
    return all(sum(mu[:i])<=sum(lam[:i]) for i in range(1,6))

@lru_cache(None)
def orbit(mu):
    out=set()
    for p in set(permutations(mu)):
        nonzero=[i for i,x in enumerate(p) if x]
        for signs in product((-1,1),repeat=len(nonzero)):
            v=list(p)
            for i,s in zip(nonzero,signs): v[i]*=s
            out.add(tuple(v))
    return tuple(out)

@lru_cache(None)
def character(lam):
    parity=lam[0]%2
    dom=[]
    def visit(prefix,top):
        if len(prefix)==5:
            u=tuple(prefix)
            if below(u,lam): dom.append(u)
            return
        for v in range(parity,top+1,2): visit(prefix+[v],v)
    visit([],lam[0])
    dom.sort(key=lambda u:dot(u,u),reverse=True)
    mult={lam:1}; maxnorm=dot(lam,lam)
    for mu in dom:
        if mu==lam: continue
        numerator=0
        for alpha in ROOTS:
            k=1
            while True:
                nu=tuple(mu[i]+k*alpha[i] for i in range(5))
                if dot(nu,nu)>maxnorm: break
                d=dominant(nu)
                if below(d,lam): numerator += 2*dot(nu,alpha)*mult.get(d,0)
                k+=1
        denominator=dot(add(lam,RHO),add(lam,RHO))-dot(add(mu,RHO),add(mu,RHO))
        assert denominator>0
        q,r=divmod(numerator,denominator)
        assert r==0,(lam,mu,numerator,denominator)
        if q: mult[mu]=q
    out={v:m for u,m in mult.items() for v in orbit(u)}
    assert sum(out.values())==dim(lam),(lam,sum(out.values()),dim(lam))
    return out

@lru_cache(200000)
def shifted_weyl(nu):
    ab=list(map(abs,nu))
    if 0 in ab or len(set(ab))<5: return None
    inversions=sum(ab[i]<ab[j] for i in range(5) for j in range(i+1,5))
    sign=(-1)**(sum(x<0 for x in nu)+inversions)
    result=tuple(v-r for v,r in zip(sorted(ab,reverse=True),RHO))
    assert min(result)>=0 and all(result[i]>=result[i+1] for i in range(4))
    return result,sign

def times_adams(lam,generator,m):
    """chi_lam times psi_m(chi_generator), by Weyl alternation."""
    out=Counter(); base=add(lam,RHO)
    for weight,multiplicity in character(generator).items():
        result=shifted_weyl(tuple(base[i]+m*weight[i] for i in range(5)))
        if result:
            irrep,sign=result; out[irrep]+=sign*multiplicity
    return {k:v for k,v in out.items() if v}

def validate():
    expected={(1,0,0,0,0):11,(0,0,0,0,1):32,(0,1,0,0,0):55,
              (0,0,0,1,0):330,(0,1,0,0,1):1408,(0,2,0,0,0):1144}
    for d,n in expected.items():
        l=highest(d); assert dim(l)==n; assert sum(character(l).values())==n
    v=highest((1,0,0,0,0)); s=highest((0,0,0,0,1))
    assert times_adams(v,v,1)=={ZERO:1,highest((0,1,0,0,0)):1,highest((2,0,0,0,0)):1}
    assert sum(n*dim(k) for k,n in times_adams(s,s,1).items())==1024
    # Independent pure-spinor Hilbert numerator, compared to representation sum.
    numerator=[1,9,34,66,66,34,9,1]
    dims=[]
    for q in range(9):
        reps=[highest((0,p,0,0,q-2*p)) for p in range(q//2+1)]
        a=sum(dim(r) for r in reps)
        b=sum(numerator[j]*math.comb(q-j+22,22) for j in range(min(q,7)+1))
        assert a==b,(q,a,b)
        dims.append(a)
    return dims

def compute(maxweight=11):
    pure_dims=validate()
    generators=[]
    for j in range(maxweight//2):
        for name,w,odd,d in [('F',2+2*j,False,(j,0,0,1,0)),
                             ('rho',3+2*j,True,(j,1,0,0,1)),
                             ('W',4+2*j,False,(j,2,0,0,0))]:
            if w<=maxweight: generators.append((name,j,w,odd,highest(d)))
    # Independent dimension-only Hilbert product, using binomial coefficients.
    scalar={(0,0):1}
    for name,j,w,odd,g in generators:
        new=Counter(); dimension=dim(g)
        for (n,f),a in scalar.items():
            for m in range((maxweight-n)//w+1):
                coefficient=math.comb(dimension,m) if odd else math.comb(dimension+m-1,m)
                new[n+m*w,f+m]+=a*coefficient
        scalar=dict(new)
    # H[n][(factor count, irrep)] = multiplicity. Newton's identity for
    # Sym(even jets) tensor Exterior(odd jets), with a factor-count fugacity.
    H=[{(0,ZERO):1}]
    start=time.time()
    for n in range(1,maxweight+1):
        acc=Counter()
        for name,j,w,odd,g in generators:
            if w>n: continue
            for m in range(1,n//w+1):
                sign=-1 if odd and m%2==0 else 1
                for (f,l),a in H[n-m*w].items():
                    for r,b in times_adams(l,g,m).items(): acc[(f+m,r)]+=w*sign*a*b
        result={}
        for key,value in acc.items():
            q,r=divmod(value,n)
            assert r==0,(n,key,value)
            assert q>=0,(n,key,q)
            if q: result[key]=q
        H.append(result)
        for f in range(n//2+1):
            assert sum(a*dim(l) for (ff,l),a in result.items() if ff==f)==scalar.get((n,f),0),(n,f)
        print('weight2',n,'blocks',len(result),'seconds',round(time.time()-start,2),flush=True)
        serial=[{'weight2':i,'factors':f,'dynkin':list(labels(l)),'multiplicity':a}
                for i,h in enumerate(H) for (f,l),a in sorted(h.items())]
        (ROOT/'certificates'/'physical-jet-characters.partial.json').write_text(json.dumps(serial,indent=2)+'\n')
    rows=[]
    for q in (3,4,5):
        n=q+6
        if n>maxweight: continue
        irreps=[highest((0,p,0,0,q-2*p)) for p in range(q//2+1)]
        for f in range(n//2+1):
            per=[H[n].get((f,r),0) for r in irreps]
            if sum(per): rows.append({'q':q,'weight2':n,'factors':f,'by_irrep':per,'total':sum(per)})
    def cochain(p,q,n):
        if p==0: reps=[highest((0,j,0,0,q-2*j)) for j in range(q//2+1)]
        elif p==1: reps=[highest((1,j,0,0,q-2-2*j)) for j in range((q-2)//2+1)]
        elif p==2: reps=[highest((0,j,0,0,q-2-2*j)) for j in range((q-2)//2+1)]
        else: raise ValueError(p)
        per={f:sum(H[n].get((f,r),0) for r in reps) for f in range(n//2+1)}
        return {'p':p,'q':q,'weight2':n,'by_factors':{k:v for k,v in per.items() if v},'dimension':sum(per.values())}
    four=[cochain(0,q,q+6) for q in range(min(maxweight-6,5)+1)]
    seven=[cochain(p,q,2*p+q) for p,qs in [(0,(6,7,8)),(1,(5,6,7)),(2,(4,5,6))] for q in qs if 2*p+q<=maxweight]
    data={'dimension_only_Hilbert_checks':True,'four_form_complex':four,'seven_form_complexes':seven,'description':'Associated-graded free on-shell physical tensor jet covariants. No differential ranks computed.',
          'pure_spinor_dims_q0_to_q8':pure_dims,'cochains':rows,
          'generators':[{'name':a,'derivatives':j,'weight2':w,'odd':o,'dynkin':list(labels(l)),'dimension':dim(l)} for a,j,w,o,l in generators]}
    (ROOT/'certificates'/'spinorial-counts.json').write_text(json.dumps(data,indent=2)+'\n')
    print(json.dumps(data,indent=2),flush=True)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--maxweight',type=int,default=11);p.add_argument('--self-test',action='store_true');args=p.parse_args()
    if args.self_test: print(validate())
    else: compute(args.maxweight)


