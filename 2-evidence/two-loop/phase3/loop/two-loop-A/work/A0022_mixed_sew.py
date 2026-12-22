"""Complete routed contraction of a mixed nine-field graph family with two hard-form cuts."""
from itertools import combinations
from math import gcd
from random import Random
from time import perf_counter
from hashlib import sha256
import json
import numpy as np
from A0021_fixture import eta,dual,mom,dot
from A0022_rank_three_waves import point
from A0021_spin_bank import physical
from A0021_closed_sew import shifted,spin,form,endpoints,sew,zero,flag_check
from A0021_metric_packet import dense,tensor
from A0021_pauli_volume import subs
from A0022_hard_flux import basis_form,cs,cut
from A0012_physical_kernels import free,dC,csr_matrix
from A0013_angular_transfer import controls
from flint import fmpq_mat
E=np.eye(11,dtype=np.int64)
def fixture(rank):
    p=point(9,128)[0] if rank==3 else mom()[1];u,v,z=E[[4,9,10]]
    hs=[np.outer(u,u),np.outer(v,v),np.outer(u,v)+np.outer(v,u)-2*np.outer(z,z)]
    q=[(-1,-1,-1),(-1,-1,1),(-1,1,-1),(-1,1,1)];rng=Random(43);S=[];bsize=[]
    for m,a in zip(p[5:],q):
        t=next(x for x in E if dot(m,x));T,ix,_=physical(m,t)
        def wt(j):
            i,s=divmod(int(j),32);return tuple(2*(int(i==k)-int(i==dual[k]))+1-2*((s>>k)&1) for k in (4,2,3))
        take=[i for i,j in enumerate(ix) if wt(j)==a];R=T[:,take];chi=R@np.array([rng.randint(-4,4) for j in take])
        chi=chi//gcd(*map(int,chi));assert all(wt(j)==a for j in np.flatnonzero(chi))
        S.append(chi);bsize.append(len(take))
    return p,hs,S,bsize
def loops(blocks):
    rng=Random(22609)
    while True:
        ks=[np.array([rng.randrange(-3,4) for j in range(11)],np.int64) for i in range(2)];ks.append(-sum(ks))
        qs=[shifted(k,m) for k,m in zip(ks,blocks)]
        if all(dot(q,q) for v in qs for q in v):return qs
def mixed(q,h,F):
    # Bit zero is the hard C. It has no CS mixed metric contact. The Maxwell block has all metric partitions.
    n=len(h)+1;last=(1<<n)-1;C=free()[0];Cq=fmpq_mat(dense(C))
    H={s:tensor(s,h+[0*h[0]]*(4-len(h))) for s in range(1,1<<len(h))}
    G=[fmpq_mat(np.eye(165,dtype=np.int64).tolist())];edges={};ranks=[];width=[];cuts=0
    for s in range(1,last+1):
        Z=fmpq_mat(165,165)
        for b in subs(s):
            if not b or (b&1 and b!=1):continue
            j=s^b;mass=dot(q[s],q[s]);assert mass
            if b==1:
                src=cs(F,q[j]);A,U,V=cut(src);ranks.append(U.ncols());width.append(A.nrows())
                full=-Cq*A/mass;z=((-Cq*U/mass)*(V*G[j]));assert z==full*G[j]
                edges[j,b]=full;Z+=z;cuts+=1
            else:
                M,d=H[b//2];A=zero(C@dC(q[s]).T@M@dC(q[j]))
                if not A.nnz:continue
                full=-fmpq_mat(dense(A))/(mass*d);edges[j,b]=full;Z+=full*G[j]
        G.append(Z)
    flags=flag_check(edges,n,G[-1]);return G[-1]*Cq/dot(q[0],q[0]),dict(compiled_updates=len(edges),ordered_flags=flags,full_CS_cuts=cuts,CS_ranks=ranks)
def run(rank):
    controls();st=perf_counter();p,h,ss,sz=fixture(rank);q=loops((p[5:],[p[0],p[2],p[3]],[p[1],p[4]]));f0=basis_form(p[0],(2,3,4));f1=basis_form(p[1],(7,8,9))
    A,ac,af=spin(q[0],ss);t0=perf_counter();B,bd=mixed(q[1],h[:2],f0);C,cd=mixed(q[2],h[2:],f1);t1=perf_counter()
    assert not np.any(sum(v[-1] for v in q))
    L=endpoints(q[0][0],q[1][0]);R=endpoints(q[0][-1],q[1][-1])
    v,n,d=sew(L,R,A,B,C);u,nn,e=sew(R,L,A.transpose(),B.transpose(),C.transpose())
    assert u==v and v,(rank,u)
    return dict(rank=rank,momenta=[v.tolist() for v in p],cartan_soft_gravitini=[[-1,-1,-1],[-1,-1,1],[-1,1,-1],[-1,1,1]],gauge_fixed_soft_dimensions=sz,
        vector_spinor_coordinates=[[[int(i),int(a[i])] for i in np.flatnonzero(a)] for a in ss],
        loop_momenta=[v[0].tolist() for v in q],all_propagator_masses=[[dot(z,z) for z in v] for v in q],
        four_gravitino_path=[ac,af],plus_path=bd,minus_path=cd,oriented_routings=af*bd['ordered_flags']*cd['ordered_flags'],
        stripped_integrand=str(v),reverse=str(u),active_slices=[n,nn],slice_hashes=[d,e],spin_seconds=t0-st,boson_seconds=t1-t0,
        sews_seconds=perf_counter()-t1,seconds=perf_counter()-st)
if __name__=='__main__':
    import sys
    print(json.dumps(dict(cases=[run(int(i)) for i in sys.argv[1:]],sector='Two full cubic CS ends, all four Grassmann-signed Pauli/gravitino singletons alternating on one path, hard C+ with H+ and H- on the second and C- with neutral H on the third; every Maxwell contact and ordered CS placement on both hard-form paths. CJS factors and graph symmetry factors stripped. Exact finite rational integrand before UV integration.'),indent=2))
