"""Actual fixed-plane nine-field family, with independent full and spectator-block contractions."""
from collections import Counter,defaultdict
from functools import cache
from hashlib import sha256
from random import Random
from time import perf_counter
import json,sys
from A0022_mixed_sew import fixture,E,mixed
from A0021_closed_sew import shifted,spin,endpoints,sew
from A0021_fixture import dot
from A0022_hard_flux import basis_form
from A0012_physical_kernels import C3
from A0013_angular_transfer import controls
from flint import fmpz_mat,fmpq_mat
import numpy as np
from fractions import Fraction

def loops(rank,ps):
    st=Random(23447)
    axes=[E[0],E[5],E[1]-E[6]] if rank==3 else [E[j] for j in (0,1,5,6)]
    axes.extend((2*E[4]-E[9],E[10]))
    assert fmpq_mat([a.tolist() for a in axes]).rank()==rank+2
    while True:
        ab=[sum((st.randint(-2,2)*v for v in axes),start=0*E[0]) for i in range(2)]
        A,B=ab;ab.append(-A-B)
        qs=[shifted(k,m) for k,m in zip(ab,ps)]
        if (A[4]*B[10]-B[4]*A[10]) and all(dot(q,q) for z in qs for q in z):return qs

def components():
    out=defaultdict(list)
    for i,t in enumerate(C3):
        w=tuple(int(j in t)-int(j+5 in t) for j in (2,3));out[w].append(i)
    return dict(out)

def blocks(M,g):
    nz={}
    for u,ix in g.items():
        for v,iy in g.items():
            arr=[[M[i][j] for j in iy] for i in ix]
            if any(x for row in arr for x in row):
                nz[u]=nz.get(u,[])+[(v,fmpz_mat(arr))]
    assert all(len(z)==1 for z in nz.values()),'a propagator has multiple spectator output charges from a fixed input'
    return {u:z[0] for u,z in nz.items()}
def merged(L,C,i):
    d=defaultdict(int)
    for j,k in enumerate(C[i]):
        if not k:continue
        for a in range(L.indptr[j],L.indptr[j+1]):
            d[int(L.indices[a])]+=int(k)*int(L.data[a])
    return {p:v for p,v in d.items() if v}
def block_sew(L,R,X,Y,Z):
    t0=perf_counter();g=components();ix={i:(j,k) for j,v in g.items() for k,i in enumerate(v)}
    A,a=X.numer_denom();B,b=Y.numer_denom();C,c=Z.numer_denom();Ax=blocks(A.tolist(),g);Bx=blocks(B.tolist(),g);C=C.tolist()
    allv=[];slices=0;small=0;scalar=0;dense=0;mid=perf_counter()
    for i in range(165):
        if i%30==0:controls()
        W=merged(L,C,i);R0=R.getrow(i);vs=0
        if W and R0.nnz:
            dense+=2*165**3
            by=defaultdict(list)
            for p,h in zip(R0.indices,R0.data):
                (u,j),(v,k)=ix[int(p)//165],ix[int(p)%165];by[u,v].append((j,k,int(h)))
            for (u,v),rows in by.items():
                if not u in Ax or not v in Bx:continue
                s,A0=Ax[u];q,B0=Bx[v];D=[[W.get(165*j+k,0) for k in g[q]] for j in g[s]]
                if not any(x for row in D for x in row):continue
                f=A0*fmpz_mat(D)*B0.transpose();small+=1
                scalar+=len(g[u])*len(g[s])*len(g[q])+len(g[u])*len(g[q])*len(g[v])
                vs+=sum(z*int(f[j,k]) for j,k,z in rows)
        allv.append(vs);slices+=bool(vs)
    return Fraction(sum(allv),int(a*b*c)),slices,sha256(str(allv).encode()).hexdigest(),dict(
        classes=len(g),largest_class=max(map(len,g.values())),left_nonzero_class_maps=len(Ax),
        right_nonzero_class_maps=len(Bx),rectangular_sews=small,scalar_products_dense=dense,
        scalar_products_blocked=scalar,setup_seconds=mid-t0,sew_seconds=perf_counter()-mid)

def run(rank):
    controls();st=perf_counter();p,h,ps,_=fixture(rank);q=loops(rank,(p[5:],[p[0],p[2],p[3]],[p[1],p[4]]))
    f0=basis_form(p[0],(2,3,4));f1=basis_form(p[1],(7,8,9));A,an,af=spin(q[0],ps)
    B,bd=mixed(q[1],h[:2],f0);C,cd=mixed(q[2],h[2:],f1)
    L=endpoints(q[0][0],q[1][0]);R=endpoints(q[0][-1],q[1][-1]);t0=perf_counter()
    v,n,hx=sew(L,R,A,B,C);dense=perf_counter()-t0
    w,m,hy,cost=block_sew(L,R,A,B,C);assert (v,n,hx)==(w,m,hy) and v
    u,k,hz,reverse=block_sew(R,L,A.transpose(),B.transpose(),C.transpose());assert u==v
    return dict(rank=rank,conditioned_dimensions=rank+2,loop_momenta=[z[0].tolist() for z in q],
        momentum_path_masses=[[dot(v,v) for v in zz] for zz in q],sum_oriented_flags=af*bd['ordered_flags']*cd['ordered_flags'],
        exact_routed=str(v),active_slices=[n,k],forward_digest=hx,reverse_digest=hz,dense_final_seconds=dense,
        forward=cost,reverse=reverse,compile_seconds=t0-st,seconds=perf_counter()-st)
if __name__=='__main__':
    print(json.dumps(dict(cases=[run(int(s)) for s in sys.argv[1:]],scope='Complete CS/Pauli/Maxwell integrand family on the fixed-plane transverse Gram support. Physical and gauge polarizations remain eleven-dimensional. No integration or complete matched product is asserted.'),indent=2))
