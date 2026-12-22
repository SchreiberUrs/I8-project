"""Full rational neutral physical inverse matrices at one actual upper fixture, without labelled loop words."""
from fractions import Fraction as Q
from itertools import combinations
from hashlib import sha256
from math import gcd,lcm
from pathlib import Path
from time import perf_counter
import json
from B10_neutral_fixture import W,fixture,boson,ch,ff,pmat,rawN,slash,dot,np
from B10_canonical_physical import tensor_frame,safe
from B10_canonical_fp import U,V,add,mul
from B10_ray_parametrix import K,KAPPA
from B10_normal_trace import fmpq_mat

def rows(M):
    c=M.tocsr();c.eliminate_zeros()
    return [(int(i),[(int(c.indices[t]),int(c.data[t])) for t in range(c.indptr[i],c.indptr[i+1])])
            for i in range(c.shape[0]) if c.indptr[i+1]>c.indptr[i]]
def calc(pieces,den):
    if not pieces:return {},Q()
    l=lcm(*(q.denominator for A,B,q in pieces))
    res={}
    for A,B,q in pieces:
        factor=q.numerator*(l//q.denominator)
        for i,rc in A:
            z=res.setdefault(i,{})
            for k,t in rc:
                if k not in B:continue
                t*=factor
                for j,u in B[k].items():z[j]=z.get(j,0)+t*u
    dat={i:{j:c for j,c in v.items() if c} for i,v in res.items()}
    dat={i:v for i,v in dat.items() if v}
    if not dat:return {},Q()
    g=gcd(*(abs(v) for row in dat.values() for v in row.values()))
    if g>1:dat={i:{j:v//g for j,v in row.items()} for i,row in dat.items()}
    return dat,Q(g,l)/den
def restrict(dat,vec,n):
    z=[0]*n
    for i,rc in dat.items():z[i]=sum(y*vec[j] for j,y in rc.items())
    return z
def physical(spec,hs,F,frame_mat):
    dim=frame_mat.shape[0]
    # Tensor/Clifford frame needed for an independent comparison with the original
    # unrotated all-subset one-source solve. Each column below is an ambient source.
    T=fmpq_mat(frame_mat.toarray().tolist());ti=T.inv();seed=[((j*47+j*j*3)%17)-8 for j in range(dim)]
    v=[int(z) for z in (T*fmpq_mat([[k] for k in seed])).entries()]
    ell=[dot(K,h) for h in hs]
    assert dot(K,U)==1
    k2=add(mul(2,V),mul(dot(K,K),U))
    hh=[add(h,mul(e,U)) for h,e in zip(hs,ell)]
    cur={0:({i:{i:1} for i in range(dim)},Q(1))}
    masks=[];data=[];scales=[];signs=[]
    total=[0]*9;nn=[0]*9;counts=[0]*9;digest=sha256()
    prim=0
    if spec=='boson':
        p0=[boson(f,k2)+2*ch(boson(f,h)) for f,h in zip(F,hh)]
        step=[[boson(f,h) for h in hh] for f in F]
        quad={(i,j):rows(ff(F[i],F[j])) for i,j in combinations(range(8),2)}
    else:
        p0=[pmat(f) for f in F]
    for n in range(1,7):
        for sub in combinations(range(8),n):
            m=sum(1<<i for i in sub);es=sum(ell[i] for i in sub);den=KAPPA+2*es
            assert den
            if spec=='RS':
                op=rawN(add(k2,*(mul(2,hh[j]) for j in sub)))
            parts=[]
            for i in sub:
                prior=cur.get(m^(1<<i))
                if prior is None:continue
                B,q=prior
                if spec=='boson':
                    mat=p0[i].copy()
                    for j in sub:
                        if j!=i:mat+=2*step[i][j]
                    a=rows(mat);c=-q/36
                else:
                    a=rows(safe(op,p0[i]));c=q/648
                if a:parts.append((a,B,c))
            if spec=='boson':
                for i,j in combinations(sub,2):
                    prior=cur.get(m^(1<<i)^(1<<j))
                    if prior is not None and quad[i,j]:parts.append((quad[i,j],prior[0],-prior[1]/9))
            B,q=calc(parts,den)
            if not q:continue
            assert n<=5
            cur[m]=(B,q);counts[n]+=1;total[n]+=sum(map(len,B.values()))
            dg=sha256()
            for i,rc in sorted(B.items()):
                for j,z in sorted(rc.items()):dg.update(f'{i},{j}={z}\n'.encode())
            digest.update(f'{m} {q} {dg.hexdigest()}\n'.encode())
            masks.append(m);data.append(restrict(B,v,dim));scales.append(q)
            signs.append((-1 if spec=='boson' else 1)*(1 if den>0 else -1))
            prim+=len(parts)
        print(spec,n,counts[n],total[n],flush=True)
    back=ti*fmpq_mat(data).transpose();old=sha256()
    for l,(m,q,sign) in enumerate(zip(masks,scales,signs)):
        z=[Q(str(back[i,l]))*q for i in range(dim)]
        if not any(z):continue
        mult=lcm(*(t.denominator for t in z))
        w=[t.numerator*(mult//t.denominator) for t in z]
        g=gcd(*w);w=[t//g*sign for t in w];factor=Q(g*sign,mult)
        nn[m.bit_count()]+=1
        old.update((str(m)+' '+str(factor)+' '+','.join(f'{j}={v}' for j,v in enumerate(w) if v)+'\n').encode())
    prior=json.loads((W/'B10-neutral-fixture.json').read_bytes())['results'][spec]
    assert [1]+nn[1:]==prior['nonzero_subset_sources'] and old.hexdigest()==prior['all_nonzero_vectors_sha256']
    return dict(dimension=dim,full_nonzero_subsets=counts,full_nonzero_matrix_entries_by_degree=total,
      nonzero_terms_in_surviving_subset_equations=prim,full_matrix_sha256=digest.hexdigest(),unrotated_all_subset_source_sha256=old.hexdigest())
def main():
    tick=perf_counter();hs,F=fixture();B,S,_,_=tensor_frame(K)
    out={}
    for sp,mat in [('RS',S),('boson',B)]:
        z=perf_counter();out[sp]=physical(sp,hs,F,mat)
        print(sp,round(perf_counter()-z,2),flush=True)
    dst=W/'B10-canonical-inverse.json'
    src=(Path(__file__),W/'B10-canonical-physical.json',W/'B10-neutral-fixture.json',W/'B10-ray-parametrix.json')
    dst.write_text(json.dumps(dict(results=out,point='full open matrices of G(k)G0(k)^-1, all 256 neutral subsets, fixture 0, as in B10 neutral fixture',
      inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print(round(perf_counter()-tick,2),sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()

