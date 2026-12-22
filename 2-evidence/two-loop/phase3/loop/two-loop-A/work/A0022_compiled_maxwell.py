"""Complete three-form Hessian on all 31 stationary subsets of the actual two-form/three-metric background."""
from itertools import combinations
from hashlib import sha256
from time import perf_counter
from random import Random
import json
from A0022_boson_tree import build,indices,dual,deriv,dualform,lith,contract,accum,plus,exterior,signs,FULL,subsets,I
from A0022_mixed_sew import E
from A0013_angular_transfer import controls
from flint import fmpq,fmpq_mat
C3=list(combinations(range(11),3));M3=[sum(1<<i for i in ix) for ix in C3];IDX={b:i for i,b in enumerate(M3)}
def all_sources(pack,F,allowed):
    R={0:dualform(F)};dens={}
    for m in sorted(subsets(allowed)):
        if m:
            out={}
            for s in subsets(m):
                if s:accum(out,lith(pack.X[s],R[m^s]))
            R[m]={j:v/m.bit_count() for j,v in out.items()}
        V={}
        for s in subsets(m):accum(V,R[m^s],pack.V[s])
        dens[m]=V
    return dens
def cs(F,D):return {FULL^q:signs(FULL^q,q)*v for q,v in exterior(F,D).items()}
def inner(A,B):return sum((v*B.get(k,0) for k,v in A.items()),fmpq(0))
def source(pack,m,k,F,D):
    return contract(tuple(a+b for a,b in zip(k,pack.P[m])),D),cs(pack.F[m],F)
def tables(pack,k):
    out={s:{} for s in range(1,32)};mx={s:{} for s in out};sc={s:{} for s in out}
    for j,b in enumerate(M3):
        if not j%30:controls()
        F=deriv(k,{b:fmpq(1)});den=all_sources(pack,F,31)
        for s in out:
            H,C=source(pack,s,k,F,den[s]);Y=H.copy();accum(Y,C)
            for i,v in Y.items():out[s][IDX[i],j]=v
            for i,v in H.items():mx[s][IDX[i],j]=v
            for i,v in C.items():sc[s][IDX[i],j]=v
    return out,mx,sc
def wedge3(dirs):
    z={0:fmpq(1)}
    for p in dirs:z=exterior(z,{1<<j:fmpq(int(v)) for j,v in enumerate(p) if v})
    return z
def parts(m):
    if not m:yield ();return
    b=m&-m;r=m^b
    for s in subsets(r):
        for p in parts(r^s):yield (s|b,)+p
def append(G,U,V):
    return fmpq_mat([[G[i,j] if i<11 and j<11 else V[i,j-11] if i<11 else U[j,i-11] if j<11 else 0
              for j in range(15)] for i in range(15)])
def det_series(A,B,n):
    # Independent directional derivative through integer-point determinants of a linear pencil.
    m=A.nrows();ds=[(A+t*B).det() for t in range(m+1)];tmp=[fmpq(1)]+[fmpq(0)]*n;out=[fmpq(0)]*(n+1)
    for j in range(m+1):
        for i in range(n+1):out[i]+=tmp[i]*ds[0]
        if j<m:
            tmp=[((tmp[i-1] if i else 0)-j*tmp[i])/(j+1) for i in range(n+1)]
            ds=[b-a for a,b in zip(ds,ds[1:])]
    return out
def check_partition(pack,m,k,dirs,B0,C0):
    A,L=dirs;Ca,Cb=map(wedge3,dirs);q0,k1=list(k),[a+b for a,b in zip(k,pack.P[m])]
    U=fmpq_mat([k1,*A]).transpose();V=fmpq_mat([q0,*L]).transpose()
    bord=append(I,U,V);zeros=fmpq_mat(11,4);D=I.det()
    def deriv_slots(blocks):
        d=len(blocks);val=fmpq(0)
        # Cache active directional sums at their required derivative order; degree d can exceed the number of active slots.
        for bits in subsets((1<<d)-1):
            H=sum((pack.h[s] for j,s in enumerate(blocks) if bits>>j&1),start=fmpq_mat(11,11))
            direct=det_series(I,H,d);z=det_series(bord,append(H,zeros,zeros),d);V0=[fmpq(1)];v=[z[0]/D]
            for i in range(1,d+1):
                V0.append((direct[i]/D-sum(V0[j]*V0[i-j] for j in range(1,i)))/2)
                v.append(z[i]/D-sum(V0[j]*v[i-j] for j in range(1,i+1)))
            val+=(-1)**(d-bits.bit_count())*v[d]
        return val
    contrib=[]
    for blocks in parts(m):
        if all(pack.h[s] for s in blocks):contrib.append([blocks,str(deriv_slots(blocks))])
    expected=sum((fmpq(v) for b,v in contrib),fmpq(0))
    va={IDX[h]:g for h,g in Ca.items()};vb={IDX[h]:g for h,g in Cb.items()}
    def ev(M):return sum((v*va.get(i,0)*vb.get(j,0) for (i,j),v in M.items()),fmpq(0))
    bymetric=ev(B0);byCS=ev(C0)
    assert expected==bymetric
    # Reverse both momenta in the full bilinear source and keep the routing offset at this stationary mask.
    kr=tuple(-v for v in k1);F=deriv(kr,Ca);v=all_sources(pack,F,m)[m];H,C=source(pack,m,kr,F,v)
    assert inner(Cb,H)==bymetric and inner(Cb,C)==byCS
    return dict(mask=m,separate_metric_placements=contrib,Maxwell=str(bymetric),CS=str(byCS),sum=str(bymetric+byCS))
def run(rank):
    st=perf_counter();pack=build(rank);k=tuple([2,-1,0,0,2,1,2,0,0,-1,1]);t0=perf_counter();A,B,C=tables(pack,k);t1=perf_counter()
    rng=Random(2989);dirs=[[[rng.randrange(-2,3) for i in range(11)] for j in range(3)] for k in range(2)]
    assert all(wedge3(z) for z in dirs);records=[]
    for m in (1,2,3,4,7,12,19,28,31):records.append(check_partition(pack,m,k,dirs,B[m],C[m]))
    dig=sha256()
    for m in A:dig.update(str([(k,str(v)) for k,v in sorted(A[m].items())]).encode())
    assert any(r['sum']!='0' for r in records if r['mask']==31)
    return dict(rank=rank,nonzeros_by_mask=[[m,len(B[m]),len(C[m]),len(A[m])] for m in A],coefficient_digest=dig.hexdigest(),
        complete_components=31*165**2,generic_decomposable_checks=records,current_seconds=t0-st,all_compiled_Hessian_seconds=t1-t0,
        independent_derivatives_seconds=perf_counter()-t1,seconds=perf_counter()-st)
if __name__=='__main__':
    print(json.dumps(dict(cases=[run(r) for r in (3,4)],scope='Full CC Maxwell plus Chern-Simons block evaluated on the complete stationary bosonic background with 3H and 2C input waves, at one regular virtual momentum. A constituent of a dressed nine-field reading; all 165 by 165 three-form indices are included.'),indent=2))
