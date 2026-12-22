"""Exact evaluation search for the 26 quartic H_tau^(1,6) covariants.
This is a leading-field-degree test, not the complete 45 -> 144 -> 415 complex.
Integer tensor contractions with bounds at every step; modular minors certify
characteristic-zero lower ranks. No files in the release are modified.
"""
from pathlib import Path
from itertools import permutations, combinations
from math import prod
import sys,json,time,hashlib
import numpy as np
from verify_source_obstruction import blade, ETA, SPINOR, bilinear, sign
ROOT=Path(__file__).resolve().parents[1]
REF=ROOT.parents[1]/'order-two-code/lower_descent'  # release edit: path relative to 2-evidence/supplementary/
sys.path.insert(0,str(REF))
from tensor_path_plan import plan
P=2147483629
eta=np.array(ETA,dtype=np.int64)
pairs=list(combinations(range(11),2));fours=list(combinations(range(11),4))

def gm(seq):
    a=np.zeros((32,32),dtype=np.int64)
    for m in range(32):n,c=blade(seq,m);a[n,m]=c
    return a
C=gm((1,3,5,7,9));s=np.zeros(32,dtype=np.int64);s[0]=s[7]=1

def bil(r):
    a=np.zeros((11,)*r,dtype=np.int64)
    for I in combinations(range(11),r):
        v=bilinear(I)
        if v:
            for J in permutations(I):a[J]=sign(J)*v
    return a
B={r:bil(r) for r in (2,5,6)}

def flux(vals):
    a=np.zeros((len(vals),11,11,11,11),dtype=np.int64)
    for j,I in enumerate(fours):
        for J in permutations(I):a[(slice(None),)+J]=sign(J)*vals[:,j]
    return a

def fixtures(n=24):
    rng=np.random.default_rng(81831)
    F=flux(rng.integers(-1,2,(n,330)))
    path=REF/'full_cubic_input.json';rhobasis=json.loads(path.read_text())['rho_substitution']
    coeff=rng.integers(-1,2,(n,1408));flat=np.zeros((n,1760),dtype=np.int64)
    for j,row in enumerate(rhobasis):
        for k,v in row.items():flat[:,j]+=int(v)*coeff[:,int(k)]
    rho=np.zeros((n,11,11,32),dtype=np.int64)
    for j,(a,b) in enumerate(pairs):rho[:,a,b]=flat[:,32*j:32*(j+1)];rho[:,b,a]=-rho[:,a,b]
    assert not np.any(sum(eta[b]*np.einsum('ij,Daj->Dai',gm((b,)),rho[:,:,b],optimize=True) for b in range(11)))
    rows={(a,b):s@C@gm((a,b)) for a,b in pairs};Q=np.zeros((n,330),dtype=np.int64)
    for j,(a,b,c,d) in enumerate(fours):
        for i,k,l,m,z in [(a,b,c,d,1),(a,c,b,d,-1),(a,d,b,c,1),(b,c,a,d,1),(b,d,a,c,-1),(c,d,a,b,1)]:
            Q[:,j]+=2*z*(rho[:,l,m]@rows[i,k])
    return F,flux(Q),hashlib.sha256(path.read_bytes()).hexdigest()

MAX_BOUND=0
CACHE={}
def contract(labels,arrays,out='Za'):
    global MAX_BOUND
    key=tuple(labels),tuple(a.shape for a in arrays),out
    if key not in CACHE:CACHE[key]=plan(labels,[a.shape for a in arrays],out,max_elements=5_000_000,max_work=300_000_000)[0]
    labels=list(labels);seen=set(out)|{'M','N'};aa=[]
    for lab,arr in zip(labels,arrays):
        arr=arr.copy()
        for k,c in enumerate(lab):
            if c not in seen:
                seen.add(c);shape=[1]*arr.ndim;shape[k]=11;arr*=eta.reshape(shape)
        aa.append(arr)
    for positions in CACHE[key]:
        other=[i for i in range(len(labels)) if i not in positions]
        labs=[labels[i] for i in positions];ar=[aa[i] for i in positions]
        keep=set(out+''.join(labels[i] for i in other));used=set(''.join(labs))
        target=''.join(sorted(used&keep));summed=used-set(target)
        dims={c:a.shape[k] for lab,a in zip(labs,ar) for k,c in enumerate(lab)}
        bound=prod(int(np.max(np.abs(a))) for a in ar)*prod(dims[c] for c in summed)
        assert bound<2**63,(bound,labs,target)
        MAX_BOUND=max(MAX_BOUND,bound)
        ans=np.zeros(tuple(dims[c] for c in target),dtype=np.int64) if not bound else np.einsum(','.join(labs)+'->'+target,*ar,optimize=False)
        assert int(np.max(np.abs(ans)))<=bound
        labels=[labels[i] for i in other]+[target];aa=[aa[i] for i in other]+[ans]
    return np.einsum(labels[0]+'->'+out,aa[0],optimize=False)

def pattern(ranks,rng):
    degrees=list(ranks)+[4]*4
    free=int(rng.integers(0,6));degrees[free]-=1
    for attempt in range(100):
        stubs=[i for i,d in enumerate(degrees) for _ in range(d)];rng.shuffle(stubs);edges=[]
        while stubs:
            i=stubs.pop();options=[j for j,k in enumerate(stubs) if k!=i]
            if not options:break
            j=int(rng.choice(options));k=stubs.pop(j);edges.append(tuple(sorted((i,k))))
        if len(edges)*2!=sum(degrees):continue
        labels=['']*6;labels[free]='a'
        for j,(i,k) in enumerate(sorted(edges)):
            c=chr(ord('b')+j);labels[i]+=c;labels[k]+=c
        return {'ranks':list(ranks),'labels':labels}
    return None

def evaluate(it,F,DF=None):
    p,q=it['ranks'];labs=it['labels'];labels=labs[:2]+['Z'+v for v in labs[2:]]
    if DF is None:value=contract(labels,[B[p],B[q]]+[F]*4)
    else:
        value=np.zeros((len(F),11),dtype=np.int64)
        for j in range(4):
            ar=[B[p],B[q]]+[F]*4;ar[j+2]=DF;value+=contract(labels,ar)
    return np.einsum('ab,b,Zb->Za',B[2],eta,value,optimize=False)

def insert(v,basis):
    v=np.asarray(v,dtype=np.int64).reshape(-1)%P
    for k,row in basis:
        if v[k]:v=(v-int(v[k])*row)%P
    nz=np.flatnonzero(v)
    if not len(nz):return False
    k=int(nz[0]);v=v*pow(int(v[k]),-1,P)%P;basis.append((k,v));return True

def detmod(A):
    a=np.array(A,dtype=np.int64)%P;d=1
    for j in range(len(a)):
        z=np.flatnonzero(a[j:,j]);assert len(z)
        k=j+int(z[0])
        if k!=j:a[[j,k]]=a[[k,j]];d=-d
        v=int(a[j,j]);d=d*v%P;a[j]=a[j]*pow(v,-1,P)%P
        for k in range(j+1,len(a)):
            if a[k,j]:a[k]=(a[k]-int(a[k,j])*a[j])%P
    return int(d%P)

def main():
    start=time.time();F,QF,inputhash=fixtures();rng=np.random.default_rng(82512)
    basis=[];patterns=[];values=[];seen=set();saved=ROOT/'certificates/seven-quartic-basis.json'
    if saved.exists():
        old=json.loads(saved.read_text());patterns=old['patterns']
        for it in patterns:
            v=evaluate(it,F).reshape(-1);assert insert(v,basis);values.append(v)
    for trial in range(20000):
        if len(basis)==26:break
        it=pattern([(2,5),(5,6)][trial%2],rng)
        if it is None:continue
        key=tuple(it['ranks']),tuple(it['labels'])
        if key in seen:continue
        seen.add(key)
        try:v=evaluate(it,F).reshape(-1)
        except ValueError:continue
        if insert(v,basis):
            patterns.append(it);values.append(v)
            rep={'rank_lower_bound':len(basis),'dimension_upper_bound':26,'patterns':patterns,
                 'prime':P,'pivot_evaluation_rows':[i for i,_ in basis],'fixture_seed':81831,'pattern_seed':82512,
                 'input_sha256':inputhash,'max_intermediate_integer_bound':MAX_BOUND,'seconds':time.time()-start}
            saved.write_text(json.dumps(rep,indent=2)+'\n')
            print('quartic basis',len(basis),'trial',trial,'seconds',round(time.time()-start,2),flush=True)
    assert len(basis)==26,('incomplete basis',len(basis))
    rows=[i for i,_ in basis];domain_minor=np.array(values,dtype=np.int64).T[rows,:];dd=detmod(domain_minor)
    closure=[];qb=[];qcols=[]
    for j,it in enumerate(patterns):
        v=evaluate(it,F,QF).reshape(-1);closure.append(v)
        if insert(v,qb):qcols.append(j)
        print('quartic closure',j+1,'rank',len(qb),'seconds',round(time.time()-start,2),flush=True)
    qrows=[i for i,_ in qb];A=np.array(closure,dtype=np.int64).T
    cd=detmod(A[np.ix_(qrows,qcols)])
    np.savez_compressed(ROOT/'certificates/seven-quartic-evaluations.npz',domain=np.array(values).T,closure=A)
    result={'status':'EXACT_EVALUATION_RANKS','domain_dimension':26,'domain_minor_rows':rows,'domain_determinant_mod_prime':dd,
            'closure_rank_lower_bound':len(qb),'closure_minor_rows':qrows,'closure_minor_columns':qcols,
            'closure_determinant_mod_prime':cd,'prime':P,'max_intermediate_integer_bound':MAX_BOUND,
            'scope':'Only the quartic F^4 sector, with linear QF. Does not settle lower-factor cycles or the full spinorial complex.',
            'seconds':time.time()-start}
    (ROOT/'certificates/seven-quartic-rank.json').write_text(json.dumps(result,indent=2)+'\n');print(result,flush=True)
if __name__=='__main__':main()

