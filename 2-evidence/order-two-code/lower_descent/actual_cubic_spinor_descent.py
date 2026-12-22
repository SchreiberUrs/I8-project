"""Full-spinor first descent on actual cubic source sectors.

Retains off-cone terms, including QF(Qrho_DF), which cannot be dropped.
All checks are exact polynomial identities at recorded admissible jets.
They do not exhaust the multilinear jet modules or construct S2.
"""
from collections import defaultdict,Counter
from itertools import combinations,product,permutations
from fractions import Fraction as Fr
from math import factorial
import json,time,argparse
import numpy as np
import actual_cubic_first_lift as a
from linearized_susy_fullspin import qF_coeff,qF_matrix,H12
from polynomial_koszul_lift import quintic_lift,tau
from dimension_half_geometric_factorization import weight
root=a.root;e=a.e;c=a.c

def form_array(compact):
    shape=(11,)*4+compact.shape[1:];arr=np.zeros(shape,dtype=np.int64)
    for key,v in a.expand4(compact).items():arr[key]=v
    return arr

def tensor(A,rank,degree=0,spinor=False):
    data=a.sparse(a.null_transform(A,rank),rank)
    if spinor:return data
    cv={0:lambda v:{():int(v)},1:a.poly_vector,2:a.poly_matrix,'mixed':mixed_polynomial}[degree]
    return {k:p for k,v in data.items() if (p:=cv(v))}

def mixed_polynomial(A):
    """s^i A_ij u^j, with u indexed32..63 and kept independent of s."""
    return {(int(i),32+int(j)):int(A[i,j]) for i,j in zip(*np.nonzero(A))}

def qflux_null(spinfield,derivative=False):
    """QF applied to a null-frame rho tensor, linear in a spinor ghost.

    The spinfield entries are matrices (rho output spinor, ghost input).
    Returns a quadratic ghost polynomial per covariant form component.
    """
    out={};prefixes=sorted({k[:1] for k in spinfield}) if derivative else [()]
    for prefix in prefixes:
        for b0,b1,b2,b3 in e.fours:
            I=(b0,b1,b2,b3);M=np.zeros((32,32),dtype=np.int64)
            for i,k,l,m,sg in [(b0,b1,b2,b3,1),(b0,b2,b1,b3,-1),(b0,b3,b1,b2,1),(b1,b2,b0,b3,1),(b1,b3,b0,b2,-1),(b2,b3,b0,b1,1)]:
                A=spinfield.get(prefix+(l,m))
                if A is not None:M+=2*sg*(a.cg((i,k))@A)
            poly=a.poly_matrix(M)
            if poly:
                for seq in permutations(I):out[prefix+seq]={mon:e.sign(seq)*v for mon,v in poly.items()}
    return out

def higher_inputs(seed):
    DW=np.zeros((11,)*5,dtype=np.int64);DD=np.zeros((11,11,330),dtype=np.int64)
    for offset in [20,21]:
        W=a.sample(seed+offset)[1]
        row=next(W[x,y,z] for x,y,z in np.ndindex(11,11,11) if np.any(W[x,y,z]))
        DW+=row[:,None,None,None,None]*W[None]
    for offset in [22,23]:
        D=a.sample(seed+offset)[2]
        j=next(j for j in range(11) if np.any(D[j]));F=D[j]
        I=next(I for I in e.fours if F[I]);k=np.array([D[(x,)+I] for x in range(11)])
        assert abs(int(F[I]))==1
        k=k//int(F[I]);ff=np.array([F[I] for I in e.fours])
        DD+=np.einsum('a,b,i->abi',k,k,ff)
    return DW,DD

def network(u,spinfields,fields,scale=1):
    """Null-frame exact contraction; spin fields stay arrays, others polys."""
    labels=set(u)
    for labs,_,_ in spinfields:labels.update(labs)
    for labs,_ in fields:labels.update(labs)
    seen=set();flips=[]
    for labs in [u]+[x[0] for x in spinfields]+[x[0] for x in fields]:
        flips.append(set(labs)&seen);seen.update(labs)
    assert sum(map(len,flips))==len(labels)
    transformed=[]
    for n,(labs,data) in enumerate(fields):
        flip=flips[1+len(spinfields)+n]
        transformed.append((labs,{tuple(a.dual(v) if x in flip else v for x,v in zip(labs,key)):val for key,val in data.items()}))
    cache={};out=defaultdict(Fr);spin_ids={x[1] for x in spinfields}
    for assignment,vals in a.join_fields(transformed):
        missing=sorted(labels-set(assignment))
        if len(spinfields)==1:
            assert set(missing)<=set(u)&set(spinfields[0][0])
            forbidden={assignment[x] for x in set(u) if x in assignment}
            forbidden|={a.dual(a.dual(assignment[x]) if x in flips[1] else assignment[x]) for x in spinfields[0][0] if x in assignment}
            exts=combinations([v for v in range(11) if v not in forbidden],len(missing));orbit=factorial(len(missing))
        else:exts=product(range(11),repeat=len(missing));orbit=1
        for ext in exts:
            ass=assignment|dict(zip(missing,ext));factors=[a.bil(tuple(ass[x] for x in u))]
            if not factors[0]:continue
            for sn,(labs,n,typ) in enumerate(spinfields):
                inds=tuple(a.dual(ass[x]) if x in flips[1+sn] else ass[x] for x in labs)
                coords=tuple(ass[x] for x in fields[n][0]);key=(sn,inds,coords)
                if key not in cache:
                    A=a.cg(inds)@vals[n];cache[key]={'matrix':a.poly_matrix,'vector':a.poly_vector,'mixed':mixed_polynomial}[typ](A)
                factors.append(cache[key])
            factors.extend(vals[n] for n in range(len(fields)) if n not in spin_ids)
            if any(not f for f in factors):continue
            coef=Fr(scale*orbit*(2**sum(v==10 for v in ass.values())),2**len(labels))
            v=factors[0]
            for f in factors[1:]:v=a.mul(v,f)
            for mon,x in v.items():out[mon]+=coef*x
    return a.clean(out)

def first(it,X,typ,Y,Z,scale):
    u,g,h,f,j,k=it['blocks']
    return network(u,[(g,0,typ)],[(h,X),(f,Y),(j+k,Z)],scale)

def raw(it,X,typX,Y,typY,Z,scale):
    u,g,h,j,k,d,f=it['blocks']
    return network(u,[(g,0,typX),(j,1,typY)],[(h,X),(k,Y),(d+f,Z)],scale)

def inputs(seed):
    R,W,DF=a.sample(seed)
    if seed>=32:
        R=a.sample(seed)[0]+a.sample(seed+1)[0]
        W=a.sample(seed+2)[1]+a.sample(seed+3)[1]
        DF=a.sample(seed+4)[2]+a.sample(seed+5)[2]
        T=np.zeros((11,11,11,32),dtype=np.int64)
        for offset in [6,7]:
            rr=a.sample(seed+offset)[0];ii=next(i for i in range(32) if np.any(rr[:,:,i]));j=next(j for j in range(11) if np.any(rr[j,:,ii]));k=rr[j,:,ii]
            T+=k[:,None,None,None]*rr[None]
        F=np.zeros((11,)*4,dtype=np.int64)
        for offset in [8,9]:
            dd=a.sample(seed+offset)[2];F+=next(x for x in dd if np.any(x))
        assert not np.any(T+T.transpose(1,2,0,3)+T.transpose(2,0,1,3))
        assert not np.any(np.einsum('a,aabi->bi',e.eta,T))
        for tt in T:assert not np.any(e.T@np.array([tt[x,y] for x,y in e.pairs]).reshape(-1))
        return R,W,DF,F,T
    # A separate null-wave Drho, satisfying all linearized rho jet identities.
    k=a.nullvec(0,1);z=a.nullvec(2,-1);B=a.wedge([k,z])
    ii=[i for i in range(32) if not np.any(sum(e.eta[j]*k[j]*e.G[j][:,i] for j in range(11))) and not np.any(sum(e.eta[j]*z[j]*e.G[j][:,i] for j in range(11)))]
    rr=np.zeros((11,11,32),dtype=np.int64);rr[:,:,ii[seed%len(ii)]]=B;T=k[:,None,None,None]*rr[None]
    assert not np.any(T+T.transpose(1,2,0,3)+T.transpose(2,0,1,3))
    assert not np.any(np.einsum('a,aabi->bi',e.eta,T))
    for tt in T:assert not np.any(e.T@np.array([tt[x,y] for x,y in e.pairs]).reshape(-1))
    F=a.wedge([a.nullvec(0,-1),a.nullvec(1,-1),a.nullvec(2,1),a.nullvec(4,1)])
    return R,W,DF,F,T

def source(sector,seed,input_data=None,progress=True):
    R,W,DF,F,T=inputs(seed) if input_data is None else input_data
    dfcomp=np.array([[D[I] for I in e.fours] for D in DF])
    H=H12();AD=np.einsum('aj,bjkl->abkl',dfcomp,H,optimize=True);AD=-AD+AD.swapaxes(0,1)
    AW=6*c.Wmat(W)
    rr=tensor(R,2,spinor=True);ff=tensor(F,4);dd=tensor(DF,5)
    qr=tensor(form_array(qF_coeff(R)),4,1)
    qt=tensor(np.array([form_array(qF_coeff(tt)) for tt in T]),5,1)
    ad=tensor(AD,2,spinor=True);aw=tensor(AW,2,spinor=True)
    qqd=qflux_null(ad)
    ss=tensor(a.sample(seed+31)[0],2,spinor=True)
    qs=tensor(form_array(qF_coeff(a.sample(seed+31)[0])),4,1)
    higher=None
    if sector in ['FrhoDW','FrhoD2F']:
        DW,DD=higher_inputs(seed)
        if sector=='FrhoDW':QT=6*np.array([c.Wmat(w) for w in DW])
        else:
            AA=np.einsum('daj,bjkl->dabkl',DD,H,optimize=True);QT=-AA+AA.swapaxes(1,2)
        higher=qflux_null(tensor(QT,3,spinor=True),derivative=True)
    out=defaultdict(Fr);start=time.time()
    for n,term in enumerate(json.loads((root/'one_derivative_candidate.json').read_text())['terms']):
        p=term['pattern'];part={}
        if term['sector']=='rho2DF':
            if sector=='rho2Drho':
                if p.get('kind')=='Q0_gauge_projection':
                    part=first(p['gauge_pattern'],rr,'vector',qs,qt,-24)
                    extra=first(p['gauge_pattern'],ss,'vector',qr,qt,24)
                else:
                    part=raw(p,rr,'vector',ss,'vector',qt,12)
                    extra=raw(p,ss,'vector',rr,'vector',qt,-12)
                for mon,v in extra.items():part[mon]=part.get(mon,0)+v
                for mon,v in part.items():out[mon]+=int(term['coefficient'])*v
                continue
            if sector not in ['rhoWDF','rhoDF2']:continue
            X=aw if sector=='rhoWDF' else ad
            if p.get('kind')=='Q0_gauge_projection':
                part=first(p['gauge_pattern'],X,'matrix',qr,dd,-2)
                if sector=='rhoDF2':
                    for mon,v in first(p['gauge_pattern'],rr,'vector',qqd,dd,2).items():part[mon]=part.get(mon,0)+v
            else:
                part=raw(p,X,'matrix',rr,'vector',dd,1)
                for mon,v in raw(p,rr,'vector',X,'matrix',dd,-1).items():part[mon]=part.get(mon,0)+v
        elif term['sector']=='FrhoDrho':
            assert p['kind']=='Q0_gauge_projection' and p['index']<110
            if sector in ['FWDrho','FDFDrho']:
                X=aw if sector=='FWDrho' else ad
                part=first(p['gauge_pattern'],X,'matrix',ff,qt,-2)
            elif sector in ['FrhoDW','FrhoD2F']:part=first(p['gauge_pattern'],rr,'vector',ff,higher,2)
            elif sector=='rho2Drho':
                part=first(p['gauge_pattern'],rr,'vector',qs,qt,24)
                for mon,v in first(p['gauge_pattern'],ss,'vector',qr,qt,-24).items():part[mon]=part.get(mon,0)+v
            else:continue
        for mon,v in part.items():out[mon]+=int(term['coefficient'])*v
        if progress and n%15==0:print(sector,n,len(a.clean(out)),time.time()-start,flush=True)
    result=a.clean(out);assert all(v.denominator==1 for v in result.values())
    return {k:int(v) for k,v in result.items()},(R,W,DF,F,T)

def main():
    p=argparse.ArgumentParser();p.add_argument('--sector',default='rhoDF2',choices=['rhoWDF','rhoDF2','FWDrho','FDFDrho','rho2Drho','FrhoDW','FrhoD2F']);p.add_argument('--seed',type=int,default=0);args=p.parse_args()
    start=time.time();src,ins=source(args.sector,args.seed)
    if args.sector=='rhoWDF' and (old:=root/f'actual_cubic_first_lift_{args.seed}.json').exists():assert src=={tuple(k):int(v) for k,v in json.loads(old.read_text())['source']}
    lift=quintic_lift(src);assert tau(lift)==src
    report={'status':'PASS_ACTUAL_CUBIC_SECTOR_FIRST_LIFT','sector':args.sector,'seed':args.seed,'source_terms':len(src),'lift_terms':len(lift),
      'source_weights':[[list(k),v] for k,v in Counter(weight(mon) for mon in src).items()],
      'normalization':'source=12 d1(cstar); g13=-lift/12',
      'source':[[list(k),str(v)] for k,v in sorted(src.items())],
      'lift':[[i,list(k),str(v)] for (i,k),v in sorted(lift.items())],
      'seconds':time.time()-start,'limits':'Admissible specialized input jets; all 32 spinor coefficients exact; not a universal jet identity; S2 not calculated.'}
    stem=root/f'actual_cubic_descent_{args.sector}_{args.seed}'
    stem.with_suffix('.json').write_text(json.dumps(report,indent=2));np.savez_compressed(str(stem)+'_inputs.npz',R=ins[0],W=ins[1],DF=ins[2],F=ins[3],T=ins[4])
    print({k:v for k,v in report.items() if k not in ['source','lift']},flush=True)

if __name__=='__main__':main()
