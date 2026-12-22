"""Complete neutral CJS spinor-ghost Green matrix for every polarization of the actual eight waves."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from time import perf_counter
from zipfile import ZipFile
import gzip,json
import numpy as np
from B10_neutral_fixture import W,fixture,slash,fm,dot
from scipy.sparse import eye
from B10_contact_exact import PACK,SEP,D2,neutral,strength
from B10_normal_trace import fmpq_mat

U=tuple(int(i==9) for i in range(11))
V=tuple(int(i==4) for i in range(11))
I32=eye(32,dtype=np.int64,format='csr')
def add(*v):
    return tuple(map(sum,zip(*v)))
def mul(k,v):
    return tuple(k*x for x in v)
def frame(k):
    b=dot(k,U);x=list(k);x[4]=x[9]=0
    # A nonzero common multiple of the spin lift. Its scalar cancels in conjugation.
    return ((2*I32+(b-1)*(slash(U)@slash(V)))@(2*b*I32-slash(tuple(x))@slash(U))).tocsr()

def sparse(M):
    z=M.tocsr();z.eliminate_zeros();z.sort_indices()
    row,col=z.nonzero()
    return [[int(i),int(j),int(z[i,j])] for i,j in zip(row,col)]
def equal(M,N):
    y=M-N;y.eliminate_zeros();assert not y.nnz

def expand(d,l1,l2,n):
    # (D+2(l1+l2)u)^-1 (D+2*l2*u)^-1 at order n.
    if n<0:return Q()
    return Q((-2)**n,d**(n+2))*sum((l1+l2)**j*l2**(n-j) for j in range(n+1))

def main():
    t=perf_counter()
    with ZipFile(PACK) as z:hard=json.loads(z.read('d9-ordinary-cut-coverage.json'))['geometries'][0]['center'][:8]
    hs=[tuple(h)+(0,)*6 for h in hard]
    phi=[]
    for i,h in enumerate(hard):
        seeds=[]
        for a in range(4):
            F=strength(tuple(h)+(0,)*5,neutral(h,a))
            blade={sum(1<<j for j in q):x for q,x in F.items()}
            G=fm(blade);equal(slash(U)@G,0*G);equal(slash(hs[i])@G,0*G)
            seeds.append(G)
        phi.append(seeds)
    A=slash(V)
    singles={};pairs={};nn=[0,0];entries=0
    for i in range(8):
        for a in range(4):
            ss=sparse(A@phi[i][a])
            if ss:singles[f'{i},{a}']=ss;entries+=len(ss)
    for i in range(8):
        for j in range(8):
            if i==j:continue
            h=slash(add(hs[i],hs[j]))
            for a in range(4):
                for b in range(4):
                    middle=phi[i][a]@A@phi[j][b]
                    v,s=sparse(A@middle),sparse(h@middle)
                    if v or s:pairs[f'{i},{a},{j},{b}']=[v,s]
                    nn[0]+=bool(v);nn[1]+=bool(s);entries+=len(v)+len(s)
    raw=dict(single_v_slash_F=singles,ordered_pair_v_and_shift=pairs)
    description=json.dumps(raw,separators=(',',':'),sort_keys=True).encode('ascii')
    packet=W/'B10-canonical-fp-tensors.json.gz'
    packet.write_bytes(gzip.compress(description,compresslevel=9,mtime=0))
    hs,F=fixture();P=[fm(f) for f in F]
    cases=0
    for k in [(2,-1,3,2,1,1,2,3,4,1,5),(-4,2,1,6,4,2,4,8,-2,3,2),(3,4,2,-5,2,1,1,2,-2,5,0)]:
        b=dot(k,U);S=frame(k)
        for i in range(8):
            equal(S@slash(add(k,hs[i]))@P[i],b*A@P[i]@S);cases+=1
            for j in range(8):
                if i==j:continue
                H=slash(add(hs[i],hs[j]))
                E=slash(add(k,hs[i],hs[j]))@P[i]@slash(add(k,hs[j]))@P[j]
                equal(S@E,b*b*(A+H)@P[i]@A@P[j]@S);cases+=1
    prior=W/'B10-ray-parametrix.json';r=json.loads(prior.read_bytes());rs=r['physical_results']['FP']
    i,j=rs['sample_subset'];idx=rs['sample_component'];k=tuple(r['ray']);d=Q(r['kappa'])
    S=fmpq_mat(frame(k).toarray().tolist())
    v=fmpq_mat([[((i*47+i*i*3)%17)-8] for i in range(32)])
    row=S.inv().tolist()[idx]
    def observed(G):
        ans=G.tocsr().toarray().tolist()
        out=fmpq_mat([row])*fmpq_mat(ans)*S*v
        return Q(str(out[0,0]))
    ll=(dot(k,hs[i]),dot(k,hs[j]));H=slash(add(hs[i],hs[j]));b=dot(k,U)
    sum_terms=[(observed(B@P[a]@A@P[c]),e,rev) for B,e in [(A,2),(H,3)] for a,c,rev in [(i,j,False),(j,i,True)]]
    coef=[]
    for n in range(21):
        value=Q(b*b,144)*sum(w*expand(d,*(ll[::-1] if rev else ll),n-e) for w,e,rev in sum_terms)
        coef.append(value*(r['scale_L']*d)**n)
    assert coef==list(map(Q,rs['sample_taylor']))
    with ZipFile(D2) as z:count=sum(bool(int(q)) for q in json.loads(z.read('d2-source-only-dual.json'))['raw_integer_covector'])
    dst=W/'B10-canonical-fp.json'
    src=(Path(__file__),packet,prior,W/'B10-neutral-inverse.json',PACK,SEP,D2)
    dst.write_text(json.dumps(dict(neutral_polarization_rows=count,covered_ordered_one_leg_columns=32,
       covered_ordered_two_leg_columns=56*16,nonzero_one_leg_columns=len(singles),nonzero_two_leg_columns=nn,
       stored_integer_entries=entries,full_spinor_covariance_checks=cases,independent_radial_coefficients=len(coef),
       tensor_record_sha256=sha256(description).hexdigest(),inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print(len(singles),nn,entries,cases,len(coef),round(perf_counter()-t,3),sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()

