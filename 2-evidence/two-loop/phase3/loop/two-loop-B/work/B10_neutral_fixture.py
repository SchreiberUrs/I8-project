"""Exact inhomogeneous Fourier response of the full coupled neutral background on a genuine A12 fixture."""
from fractions import Fraction as Q
from itertools import combinations
from math import gcd,lcm
from hashlib import sha256
from zipfile import ZipFile
from pathlib import Path
from time import perf_counter
import json
from B10_neutral_inverse import W,A,boson,ff,rawN,pmat,slash,fm,dual,csr_matrix,np
from B10_contact_exact import PACK,SEP,D2,neutral,strength

def dot(x,y):
    return sum(a*y[dual(i)] for i,a in enumerate(x))

def fixture():
    with ZipFile(PACK) as z:
        hs=json.loads(z.read('d9-ordinary-cut-coverage.json'))['geometries'][0]['center'][:8]
    with ZipFile(SEP) as z:
        r=json.loads(z.read('compact-fixed-reference-tests.json'))['fixtures'][0]
    with ZipFile(D2) as z:
        assert int(json.loads(z.read('d2-source-only-dual.json'))['raw_integer_covector'][0])
    F=[]
    for h,a in zip(hs,r[2]):
        pot={}
        for j,v in enumerate(a):
            for w,n in neutral(h,j).items():pot[w]=pot.get(w,0)+v*n
        f=strength(tuple(h)+(0,)*6,pot)
        F.append({sum(1<<j for j in key):v for key,v in f.items()})
    return [tuple(h)+(0,)*6 for h in hs],F

def operator(A):
    T=A.tocoo()
    return T.row,T.col,T.data.astype(object),T.shape

def apply(B,x):
    row,col,data,shape=B
    out=np.zeros(shape[0],dtype=object)
    np.add.at(out,row,data*x[col])
    return out

def ch(B):
    co=B.tocoo()
    z=(co.row>=66)&(co.col<66)
    return csr_matrix((co.data[z],(co.row[z],co.col[z])),shape=B.shape)

def pack(vec,z):
    if not any(vec):
        return vec,Q()
    g=gcd(*(int(q) for q in vec))
    vec=vec//g
    return vec,z*g
def combine(payload,dim):
    payload=[(x,r) for x,r in payload if r and any(x)]
    if not payload:return np.zeros(dim,dtype=object),Q()
    mult=lcm(*(r.denominator for _,r in payload))
    v=np.zeros(dim,dtype=object)
    for x,r in payload:v+=x*(mult//r.denominator*r.numerator)
    return pack(v,Q(1,mult))

def run(spec,hs,F,k,kin):
    dim={'FP':32,'RS':352,'boson':231}[spec]
    base={};directions={};quadratic={}
    for i,fi in enumerate(F):
        if spec=='boson':
            base[i]=operator(boson(fi,k)+ch(boson(fi,hs[i])))
            directions[i]=[operator(boson(fi,tuple(int(j==a) for j in range(11)))) for a in range(4)]
        else:base[i]=operator(fm(fi) if spec=='FP' else pmat(fi))
    if spec=='boson':
        quadratic={(i,j):operator(ff(F[i],F[j])) for i,j in combinations(range(8),2)}
    n=(-1,-2,-3,-5,-1,0,0,0,0,1,0)
    H1,H2=kin
    offset=-H1*dot(k,n)**2/2+H2*k[-1]**2
    v0=np.array([((j*47+j*j*3)%17)-8 for j in range(dim)],dtype=object)
    cur={0:(v0,Q(1))}
    counts=[1]+[0]*8;samples={};dig=sha256()
    for size in range(1,9):
        for sub in combinations(range(8),size):
            index=sum(1<<i for i in sub)
            h=tuple(sum(hs[i][j] for i in sub) for j in range(11))
            q=tuple(a+b for a,b in zip(k,h))
            den=dot(q,q)+offset
            assert den and dot(q,n)==dot(k,n)
            pieces=[]
            for i in sub:
                vec,r=cur[index^(1<<i)]
                if not r:continue
                u=apply(base[i],vec)
                if spec=='boson':
                    for j,op in enumerate(directions[i]):
                        w=h[j]-hs[i][j]
                        if w:u+=w*apply(op,vec)
                    r/=18
                pieces.append((u,r))
            if spec=='boson':
                for i,j in combinations(sub,2):
                    vec,r=cur[index^(1<<i)^(1<<j)]
                    if r:pieces.append((apply(quadratic[i,j],vec),r/9))
            u,r=combine(pieces,dim)
            if r:
                if spec=='RS':
                    u=apply(operator(rawN(q)),u)
                    r/=(-324)
                elif spec=='FP':
                    u=apply(operator(slash(q)),u)
                    r/=(-12)
            u,r=pack(u,-r/den)
            cur[index]=u,r
            if r:
                counts[size]+=1
                if size not in samples:
                    j=next(j for j,t in enumerate(u) if t)
                    samples[size]=(sub,j,str(int(u[j])*r))
                dig.update((str(index)+' '+str(r)+' '+','.join(f'{j}={v}' for j,v in enumerate(u) if v)+'\n').encode())
    cap={'RS':5,'FP':2,'boson':5}[spec]
    assert not any(counts[cap+1:]),(spec,counts)
    return dict(nonzero_subset_sources=counts,first_nonzero_by_degree=samples,all_nonzero_vectors_sha256=dig.hexdigest())

def main():
    hs,F=fixture()
    k=(2,-1,3,2,1,1,2,3,4,1,5)
    t=perf_counter();results={}
    for name in ('FP','RS','boson'):
        results[name]=run(name,hs,F,k,(Q(1,8),Q(1,3)))
        print(name,results[name]['nonzero_subset_sources'],round(perf_counter()-t,2),flush=True)
    dest=W/'B10-neutral-fixture.json'
    docs=(Path(__file__),W/'B10_neutral_inverse.py',W/'B10-neutral-inverse.json',PACK,SEP,D2)
    dest.write_text(json.dumps(dict(row=0,k=k,kinetic_perturbations=['1/8','1/3'],results=results,
      units='Normalized homogeneous seed at k. CJS units for flux connections as specified in source; ordinary Fourier-symbol convention.',
      inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in docs}),indent=2)+'\n',encoding='utf-8')
    print(sha256(dest.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()
