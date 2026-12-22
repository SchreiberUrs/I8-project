"""Actual rho*W*DF sector of 12 d1(cstar), off the pure-spinor cone.

Sparse field inputs; all 32 commuting spinor variables remain symbolic.
This is a specialized input check, NOT a universal multilinear certificate.
Uses the unchanged 97-term candidate. No lower-source polynomial is guessed.
"""
from collections import defaultdict, Counter
from functools import lru_cache
from itertools import permutations, product, combinations
from math import factorial
from pathlib import Path
from fractions import Fraction
import json, time, argparse
import numpy as np
import secondary_exact as e
from linearized_susy_fullspin import qF_coeff
import cubic_descent_engine as c

root=Path(__file__).parent
P=np.zeros((11,11),dtype=np.int64)
for j in range(5):P[2*j,2*j]=P[2*j,2*j+1]=P[2*j+1,2*j]=1;P[2*j+1,2*j+1]=-1
P[10,10]=1
NG=np.einsum('ab,bij->aij',P,np.array(e.G))
def dual(a):return a^1 if a<10 else 10

@lru_cache(None)
def gamma_null(indices):
    if not indices:return np.eye(32,dtype=np.int64)
    a=indices[0];tail=indices[1:];out=NG[a]@gamma_null(tail)
    if a<10 and a%2==0 and a+1 in tail:
        assert tail[0]==a+1
        out=out-2*gamma_null(tail[1:])
    return out

def null_transform(a,rank):
    for axis in range(rank):
        a=np.moveaxis(np.tensordot(P,a,axes=(1,axis)),0,axis)
    return a

def clean(v):return {k:a for k,a in v.items() if a}

def poly_matrix(A):
    ans=defaultdict(int)
    for i,j in zip(*np.nonzero(A)):
        ans[tuple(sorted((int(i),int(j))))]+=int(A[i,j])
    return clean(ans)

def poly_vector(v):return {(int(i),):int(v[i]) for i in np.flatnonzero(v)}

@lru_cache(None)
def cg_sorted(indices):
    return e.CC@gamma_null(indices)

ZERO=np.zeros((32,32),dtype=np.int64)
def cg(indices):
    if len(set(indices))!=len(indices):return ZERO
    A=cg_sorted(tuple(sorted(indices)))
    return A if e.sign(indices)==1 else -A

@lru_cache(None)
def bil_sorted(indices):return poly_matrix(cg_sorted(indices))

def bil(indices):
    if len(set(indices))!=len(indices):return {}
    p=bil_sorted(tuple(sorted(indices)))
    return p if e.sign(indices)==1 else {k:-v for k,v in p.items()}

def mul(p,q):
    out=defaultdict(int)
    for a,x in p.items():
        for b,y in q.items():out[tuple(sorted(a+b))]+=x*y
    return clean(out)

def expand4(compact):
    out={}
    for I,v in zip(e.fours,compact):
        if not np.any(v):continue
        for seq in permutations(I):out[seq]=e.sign(seq)*v
    return out

def sparse(a,rank):
    ans={}
    for key in np.ndindex(a.shape[:rank]):
        if np.any(a[key]):ans[key]=a[key]
    return ans

def join_fields(factors):
    """Sparse natural join of vector-index supports; keep factor values."""
    states=[({}, {})];remaining=list(enumerate(factors))
    while remaining:
        assigned=set(states[0][0]) if states else set()
        pos,(idx,(lab,data))=min(enumerate(remaining),key=lambda x:(-len(set(x[1][1][0])&assigned),len(x[1][1][1])))
        remaining.pop(pos)
        overlap=tuple(k for k in lab if k in assigned)
        lookup=defaultdict(list)
        for coords,value in data.items():
            d=dict(zip(lab,coords))
            if len(d)!=len(lab):raise ValueError('Repeated index within field')
            lookup[tuple(d[k] for k in overlap)].append((d,value))
        nxt=[]
        for d,values in states:
            for dd,value in lookup[tuple(d[k] for k in overlap)]:
                nxt.append((d|dd,values|{idx:value}))
        states=nxt
    return states

def contract(pattern,sector,R,W,DF,QF,cache):
    """Return polynomial, with 12Q factors and odd Leibniz signs."""
    out=defaultdict(int)
    kind=pattern.get('kind','raw')
    if kind=='Q0_gauge_projection':
        it=pattern['gauge_pattern'];p,r=it['family'];u,g,h,f,j,k=it['blocks']
        # Q_W c_rho2DF = -12 B_p (sbar Gamma_r Wmat s) QF(rho) DF.
        # The other summand is Q_W QF=0 off cone, checked separately.
        cases=[(-12,[(h,W),(f,QF),(j+k,DF)],u,[(g,0,'matrix')],1)]
    else:
        p,r,t=pattern['family'];u,g,h,j,k,d,f=pattern['blocks']
        cases=[(6,[(h,W),(k,R),(d+f,DF)],u,[(g,0,'matrix'),(j,1,'vector')],None),
               (-6,[(h,R),(k,W),(d+f,DF)],u,[(g,0,'vector'),(j,1,'matrix')],None)]
    for scale,fields,u,spinfields,linear_field in cases:
        all_labels=set(u)
        for labs,_ in fields:all_labels.update(labs)
        for labs,_,_ in spinfields:all_labels.update(labs)
        # Each vector index occurs twice. Raise its second occurrence with
        # 2*h^{-1}, postponing the common factor 2^(-number of indices).
        seen=set();flips=[]
        for labs in [u]+[x[0] for x in spinfields]+[x[0] for x in fields]:
            flip={x for x in labs if x in seen};flips.append(flip);seen.update(labs)
        assert sum(len(x) for x in flips)==len(all_labels)
        transformed=[]
        for n,(labs,data) in enumerate(fields):
            flip=flips[1+len(spinfields)+n]
            transformed.append((labs,{tuple(dual(a) if x in flip else a for x,a in zip(labs,key)):v for key,v in data.items()}))
        for assignment,vals in join_fields(transformed):
            missing=sorted(all_labels-set(assignment))
            if kind=='Q0_gauge_projection':
                assert set(missing)<=set(u)&set(spinfields[0][0])
                # Missing indices join B to the only gamma factor. Their
                # partner occurrences are dualized, preserving permutation
                # symmetry but changing the excluded values.
                forbidden={assignment[x] for x in set(u) if x in assignment}
                forbidden|={dual(dual(assignment[x]) if x in flips[1] else assignment[x]) for x in spinfields[0][0] if x in assignment}
                exts=combinations([a for a in range(11) if a not in forbidden],len(missing))
                orbit_factor=factorial(len(missing))
            else:exts=product(range(11),repeat=len(missing));orbit_factor=1
            for ext in exts:
                ass=assignment|dict(zip(missing,ext))
                B=bil(tuple(ass[x] for x in u))
                if not B:continue
                factors=[B]
                for sn,(labs,n,typ) in enumerate(spinfields):
                    inds=tuple(dual(ass[x]) if x in flips[1+sn] else ass[x] for x in labs)
                    field_flip=flips[1+len(spinfields)+n]
                    coords=tuple(dual(ass[x]) if x in field_flip else ass[x] for x in fields[n][0])
                    ck=(typ,inds,fields[n][0],coords,id(fields[n][1]))
                    if ck not in cache:
                        A=cg(inds)@vals[n]
                        cache[ck]=poly_matrix(A) if typ=='matrix' else poly_vector(A)
                    factors.append(cache[ck])
                if any(not x for x in factors):continue
                if linear_field is not None:factors.append(poly_vector(vals[linear_field]))
                if any(not x for x in factors):continue
                factor=Fraction(scale*orbit_factor*int(vals[2])*(2**sum(a==10 for a in ass.values())),2**len(all_labels))
                v=factors[0]
                for fct in factors[1:]:v=mul(v,fct)
                for mon,a in v.items():out[mon]+=factor*a
    return clean(out)

def nullvec(i,sg):
    a=np.zeros(11,dtype=np.int64);a[2*i]=1;a[2*i+1]=sg;return a

def wedge(vectors):
    rank=len(vectors);out=np.zeros((11,)*rank,dtype=np.int64)
    for seq in permutations(range(rank)):
        term=vectors[seq[0]]
        for i in seq[1:]:term=np.multiply.outer(term,vectors[i])
        out+=e.sign(seq)*term
    return out

def sample(seed):
    rng=np.random.default_rng(seed)
    def vecs(n):
        ids=rng.choice(5,n,replace=False)
        return [nullvec(int(i),int(rng.choice([-1,1]))) for i in ids]
    k,z=([nullvec(0,1),nullvec(1,1)] if seed<32 else vecs(2));A=wedge([k,z]);W=np.einsum('ab,cd->abcd',A,A)
    assert not np.any(np.einsum('abad,a->bd',W,e.eta))
    assert not np.any(W-W.transpose(0,2,1,3)+W.transpose(0,2,3,1))
    u,v=([nullvec(2,-1),nullvec(3,-1)] if seed<32 else vecs(2));B=wedge([u,v])
    admissible=[i for i in range(32) if not np.any(sum((e.eta[a]*u[a]*e.G[a][:,i] for a in range(11)))) and not np.any(sum((e.eta[a]*v[a]*e.G[a][:,i] for a in range(11))))]
    spin=int(admissible[seed%len(admissible)] if seed<32 else rng.choice(admissible));R=np.zeros((11,11,32),dtype=np.int64);R[:,:,spin]=B
    assert not np.any(e.T@np.array([R[a,b] for a,b in e.pairs]).reshape(-1))
    vs=([nullvec(0,-1),nullvec(1,-1),nullvec(2,1),nullvec(3,1)] if seed<32 else vecs(4));F=wedge(vs);DF=vs[0][:,None,None,None,None]*F[None]
    assert not np.any(np.einsum('a,aabcd->bcd',e.eta,DF))
    # dF=0 follows directly from DF=k tensor(k wedge z wedge u wedge v).
    return R,W,DF

def source(R,W,DF,progress=True):
    wm=c.Wmat(W);qf=qF_coeff(R)
    from linearized_susy_fullspin import qF_matrix
    qq=qF_matrix(wm);assert not np.any(qq+qq.swapaxes(-1,-2))
    qf_full=np.zeros((11,11,11,11,32),dtype=np.int64)
    for key,val in expand4(qf).items():qf_full[key]=val
    rr,ww,dd,ff=sparse(null_transform(R,2),2),sparse(null_transform(wm,2),2),sparse(null_transform(DF,5),5),sparse(null_transform(qf_full,4),4)
    data=json.loads((root/'one_derivative_candidate.json').read_text())
    out=defaultdict(int);cache={};start=time.time()
    for n,term in enumerate(data['terms']):
        if term['sector']!='rho2DF':continue
        part=contract(term['pattern'],term['sector'],rr,ww,dd,ff,cache)
        for mon,a in part.items():out[mon]+=int(term['coefficient'])*a
        if progress and n%10==0:print('actual source',n,len(clean(out)),time.time()-start,flush=True)
    out=clean(out)
    assert all(v.denominator==1 for v in out.values())
    return {k:int(v) for k,v in out.items()}

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--seed',type=int,default=81001);args=parser.parse_args()
    start=time.time();R,W,DF=sample(args.seed);src=source(R,W,DF)
    weights=Counter()
    from dimension_half_geometric_factorization import weight
    for mon in src:weights[weight(mon)]+=1
    print('source ready',len(src),'weights',weights,'seconds',time.time()-start,flush=True)
    from polynomial_koszul_lift import quintic_lift,tau
    lift=quintic_lift(src);assert tau(lift)==src
    # Our source is +12 d1(cstar); actual g13=-lift/12 in these units.
    result={'status':'PASS_ACTUAL_CUBIC_SECTOR_FIRST_LIFT','sector':'rho W DF','seed':args.seed,'source_terms':len(src),'lift_terms':len(lift),
        'source_weights':[[list(k),v] for k,v in weights.items()],'full_32_spinor_polynomial':True,'exact_tau_lift_identity':True,
        'normalization':'source=12 d1(cstar)|rho W DF; g13=-lift/12',
        'limits':'One admissible decomposable input triple, not universal multilinear coverage; dimension-two S2 not constructed.',
        'source':[[list(k),str(v)] for k,v in sorted(src.items())],
        'lift':[[a,list(mon),str(v)] for (a,mon),v in sorted(lift.items())],
        'seconds':time.time()-start}
    (root/f'actual_cubic_first_lift_{args.seed}.json').write_text(json.dumps(result,indent=2))
    np.savez_compressed(root/f'actual_cubic_first_lift_{args.seed}_inputs.npz',R=R,W=W,DF=DF)
    print({k:v for k,v in result.items() if k not in ['source','lift']},flush=True)

if __name__=='__main__':main()
