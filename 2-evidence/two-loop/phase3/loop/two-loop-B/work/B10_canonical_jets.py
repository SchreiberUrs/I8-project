"""Full open radial symbol matrices through degree 20 using two streaming layers at the fixed neutral fixture."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import gcd,lcm
from pathlib import Path
from time import perf_counter
import json
from B10_canonical_inverse import W,fixture,boson,ch,ff,pmat,rawN,slash,dot,np,rows,tensor_frame,safe,fmpq_mat
from B10_canonical_fp import U,V,add,mul
from B10_ray_parametrix import K,KAPPA,L,RAY_SCALE
from B10_ray_recheck import poly_mul,series

def add_scaled(acc,B,k):
    if not k:return
    for i,rc in B.items():
        z=acc.setdefault(i,{})
        for j,x in rc.items():z[j]=z.get(j,0)+k*x
def left(acc,A,B,k):
    for i,rc in A:
        z=acc.setdefault(i,{})
        for t,v in rc:
            if t not in B:continue
            v*=k
            for j,y in B[t].items():z[j]=z.get(j,0)+v*y
def clean(acc):
    ans={}
    for i,rc in acc.items():
        z={j:x for j,x in rc.items() if x}
        if z:ans[i]=z
    return ans
def digest(B):
    d=sha256()
    for i,rc in sorted(B.items()):
        for j,v in sorted(rc.items()):d.update(f'{i},{j}={v}\n'.encode())
    return d.hexdigest()
def coeff_used(S,ell):
    r=len(S);D=2**r-1+r
    za=Q(1,RAY_SCALE);den=[Q(1)]
    for n in range(1,r+1):
        for I in combinations(S,n):
            den=poly_mul(den,[1,2*L*sum(ell[i] for i in I)])
    v=series(den,za);assert v
    w=[za**j*series(den[:D-j+1],za)/v if j<=D else Q() for j in range(21)]
    z=lcm(*(x.denominator for x in w));return z,[int(x*z) for x in w]
def source_data(spec,hs,F,ell):
    hh=[add(h,mul(e,U)) for h,e in zip(hs,ell)]
    k2=add(mul(2,V),mul(dot(K,K),U))
    if spec=='boson':
        A1=[rows(boson(f,k2)) for f in F];act1=-L//36
        h0=[ch(boson(f,h)) for f,h in zip(F,hh)]
        step=[[boson(f,h) for h in hh] for f in F]
        quad={(i,j):rows(ff(F[i],F[j])) for i,j in combinations(range(8),2)}
    else:
        P=[pmat(f) for f in F];op=rawN(k2);A1=[rows(safe(op,f)) for f in P];act1=L//648
    out={}
    for r in range(1,6):
        for S in combinations(range(8),r):
            m=sum(1<<i for i in S)
            first=[(m^(1<<i),A1[i],act1) for i in S];second=[]
            if spec=='RS':op=rawN(add(*(hh[i] for i in S)))
            for i in S:
                if spec=='boson':
                    h=h0[i].copy()
                    for j in S:
                        if j!=i:h+=step[i][j]
                    A2=rows(h);scale=-RAY_SCALE*L//18
                else:A2=rows(safe(op,P[i]));scale=RAY_SCALE*L//324
                if A2:second.append((m^(1<<i),A2,scale))
            if spec=='boson':
                for i,j in combinations(S,2):
                    if quad[i,j]:second.append((m^(1<<i)^(1<<j),quad[i,j],-RAY_SCALE*L//9))
            out[m]=(S,first,second,-2*L*sum(ell[i] for i in S))
    return out
def run(spec,hs,F,T0):
    ell=[dot(K,h) for h in hs];n=T0.shape[0]
    J=json.loads((W/'B10-ray-parametrix.json').read_bytes())['physical_results'][spec]
    I=sum(1<<i for i in J['sample_subset']);srow=J['sample_component']
    op=source_data(spec,hs,F,ell)
    weights={m:coeff_used(S,ell) for m,(S,_,_,_) in op.items() if len(S)<=4}
    frozen={m:{} for m in weights}
    tmat=fmpq_mat(T0.toarray().tolist());inv=tmat.inv()
    x=[int(v) for v in (tmat*fmpq_mat([[((i*47+i*i*3)%17)-8] for i in range(n)])).entries()]
    dual=[Q(str(inv[srow,j])) for j in range(n)]
    v1={0:{i:{i:1} for i in range(n)}};v2={}
    top=sha256();first=[0]*6;records=[]
    for d in range(1,21):
        now={};nz=0;counts=[0]*6
        for m,(S,one,two,beta) in op.items():
            if d<len(S):continue
            Y={}
            if m in v1:add_scaled(Y,v1[m],beta)
            for sources,ops in ((v1,one),(v2,two)):
                for ix,A,scale in ops:
                    if ix in sources:left(Y,A,sources[ix],scale)
            Y=clean(Y)
            if Y:
                now[m]=Y;counts[len(S)]+=1;nz+=sum(len(y) for y in Y.values())
                if m in weights:add_scaled(frozen[m],Y,weights[m][1][d])
                if d==20:top.update(f'{m} {digest(Y)}\n'.encode())
        obs=sum(dual[i]*sum(val*x[j] for j,val in rc.items()) for i,rc in now.get(I,{}).items())
        assert obs==Q(J['sample_taylor'][d])
        records.append(dict(radial_degree=d,full_nonzero_subsets=counts,nonzero_matrix_entries=nz))
        for j in range(1,6):
            if counts[j] and not first[j]:first[j]=d
        v2,v1=v1,now
        if d in (4,8,12,16,20):print(spec,'radial',d,'entries',nz,flush=True)
    invcheck=sha256();finite_entries=0
    for m,(S,_,_,_) in op.items():
        if m not in weights:continue
        B=clean(frozen[m])
        if not B:continue
        c=gcd(*(abs(z) for rc in B.values() for z in rc.values()))
        if KAPPA+2*sum(ell[i] for i in S)<0:c=-c
        B={i:{j:z//c for j,z in rc.items()} for i,rc in B.items()}
        fac=Q(c,weights[m][0]);finite_entries+=sum(map(len,B.values()))
        invcheck.update(f'{m} {fac} {digest(B)}\n'.encode())
    ref=json.loads((W/'B10-canonical-inverse.json').read_bytes())['results'][spec]
    assert not any(ref['full_nonzero_subsets'][5:]) and invcheck.hexdigest()==ref['full_matrix_sha256']
    return dict(radial_layers=records,first_order_at_each_flux_degree=first,order_twenty_matrices_sha256=top.hexdigest(),
       all_finite_matrix_entries_crosschecked=finite_entries,finite_reconstruction_sha256=invcheck.hexdigest())
def main():
    tick=perf_counter();hs,F=fixture();B,S,_,_=tensor_frame(K);data={}
    for spec,T in [('RS',S),('boson',B)]:
        t=perf_counter();data[spec]=run(spec,hs,F,T)
        print(spec,'seconds',round(perf_counter()-t,2),flush=True)
    dst=W/'B10-canonical-jets.json';src=(Path(__file__),W/'B10-canonical-inverse.json',W/'B10-canonical-physical.json',W/'B10-ray-parametrix.json')
    dst.write_text(json.dumps(dict(results=data,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print(round(perf_counter()-tick,2),sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()

