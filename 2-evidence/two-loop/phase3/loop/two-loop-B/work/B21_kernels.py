"""Open Pauli switches, compiled form Hessian and two-CS self-energy for the limiting physical waves."""
import argparse
from collections import defaultdict
from functools import cache
from itertools import combinations, product
from math import lcm
from types import SimpleNamespace
import gzip
import struct
from B21_common import WORK, controls, record, timing, sha256, perf_counter, process_time, json
from A0022_boson_tree import subsets, op, trace
from A0022_compiled_maxwell import all_sources
from A0012_physical_kernels import free, dC, pauli_templates, csr, eye, kron, csr_matrix
from A0021_closed_sew import endpoints
from A0021_fixture import eta, dual, dot
from A0021_metric_packet import tensor
from flint import fmpq, fmpq_mat
import numpy as np

EYE=np.eye(11,dtype=np.int64)
C2=list(combinations(range(11),2))
C3=list(combinations(range(11),3))
C4=list(combinations(range(11),4))
M4=[sum(1<<i for i in q) for q in C4]
IDX={v:i for i,v in enumerate(M4)}


def sign(values):
    return (-1)**sum(a>b for i,a in enumerate(values) for b in values[i+1:])


def dual_blade(axes,table):
    q=tuple(dual[i] for i in axes)
    return table.index(tuple(sorted(q))),sign(q)


def wedge(e,blades,target):
    w=np.zeros((len(target),len(blades)),np.int64)
    ids={s:i for i,s in enumerate(target)}
    for j,b in enumerate(blades):
        for i in np.flatnonzero(e):
            if i not in b:
                z=(int(i),)+b
                w[ids[tuple(sorted(z))],j]=int(e[i])*sign(z)
    return csr_matrix(w)


def forms():
    C=free()[0]
    m2=np.zeros((55,55),np.int64)
    for j,q in enumerate(C2):
        i,sg=dual_blade(q,C2);m2[i,j]=sg
    m2=csr_matrix(m2)
    # Unit positive normals n=e4+e9/2 and z=e10. nn and nz use 2n to keep integers.
    n=wedge(2*EYE[4]+EYE[9],C2,C3);z=wedge(EYE[10],C2,C3)
    return [C,z@m2@z.T,n@m2@z.T+z@m2@n.T,n@m2@n.T]


def prove_short():
    C=free()[0]
    two=kron(C,C,format='csr')
    rng=np.random.default_rng(2101);examples=[]
    det=-1
    for trial in range(2):
        controls()
        k=rng.integers(-3,4,11,dtype=np.int64)
        x=rng.integers(-2,3,330,dtype=np.int64);y=rng.integers(-2,3,330,dtype=np.int64)
        X=dC(k).T@x;Y=dC(k).T@y
        def full(a,b):
            a=csr_matrix(C@X)@endpoints(k,a);b=csr_matrix(C@Y)@endpoints(k,b)
            return int((a@two@b.T).toarray()[0,0])
        total=sum(int(eta[i,j])*full(EYE[i],EYE[j]) for i,j in zip(*np.nonzero(eta)))
        expected=det*20*7*dot(k,k)*int(X@C@Y)
        assert total==expected and total
        q=dot(k,EYE[0])*EYE[1]-dot(k,EYE[1])*EYE[0]
        # Use a non-null transverse combination, then independently test a null direction too.
        t=dot(k,EYE[0])*EYE[6]-dot(k,EYE[6])*EYE[0]
        ck=[]
        for q0 in (q,q+t):
            assert dot(k,q0)==0
            w=wedge(q0,C2,C3)
            m2=np.zeros((55,55),np.int64)
            for j,z in enumerate(C2):
                i,sg=dual_blade(z,C2);m2[i,j]=sg
            val=det*20*dot(k,k)*(dot(q0,q0)*int(X@C@Y)-int((X@w)@m2@(w.T@Y)))
            z=full(q0,q0)
            assert z==val
            ck.append([q0.tolist(),z])
        examples.append([k.tolist(),total,ck])
    return examples


def background(site):
    h={};pack=SimpleNamespace(X={},V={0:fmpq(1)})
    g=fmpq_mat(eta.tolist());u={0:g};zero=0*g
    for row in site['currents']:
        m=row['mask'];v=zero+zero
        for i,z in row['metric']:v[i//11,i%11]=fmpq(z)
        h[m]=v
        u[m]=-g*sum((h[s]*u[m^s] for s in subsets(m) if s),start=zero)
        x=-sum((s.bit_count()*u[m^s]*h[s] for s in subsets(m) if s),start=zero)
        pack.X[m]=op(x);pack.V[m]=fmpq(row['metric_density'])
    return pack


def four_density(site, pack=None):
    p=background(site) if pack is None else pack
    c4=[dual_blade(q,C4) for q in C4]
    # A21 uses a contravariant momentum in dC(k); lower both slots of A22's density.
    full={};single={}
    for j,mask in enumerate(M4):
        if j%25==0:controls()
        jj,sj=c4[j]
        den=all_sources(p,{mask:fmpq(1)},127)
        for subset,acc in ((127,full),(1,single)):
            for b,v in den[subset].items():
                ii,si=c4[IDX[b]]
                if v:acc[ii,jj]=si*sj*v
    assert all(full.get((j,i),0)==v for (i,j),v in full.items())
    assert len(full)==1164
    # Compare all singleton components with independently differentiated A21 Cartesian metric data.
    old,fac=tensor(1,[np.outer(EYE[4],EYE[4]),0*eta,0*eta,0*eta])
    a=old.tocoo()
    assert single=={(int(i),int(j)):fmpq(int(v),fac) for i,j,v in zip(a.row,a.col,a.data) if v}
    den=lcm(*(int(v.q) for v in full.values()))
    return [(i,j,int(v*den)) for (i,j),v in sorted(full.items())],den


def spin_data(site):
    C,g,S,lower=free();_,f,a,b,w=pauli_templates()
    out=[]
    for wave in site['spin_waves']:
        chi=np.zeros(352,np.int64)
        for i,z in wave:chi[i]=z
        t=csr(f,b,chi[a]*w,(330,352));t.eliminate_zeros();out.append(t)
    blocks=[];stat=[]
    for i in range(11):
        controls()
        R=S@kron(eye(11,format='csr',dtype=np.int64),g[i],format='csr')@S@lower
        R.eliminate_zeros()
        assert not (R-R.T).nnz
        # Each native product is an integer sparse sum with a bound based on the actual partial matrix.
        Z=out[0]@R
        assert 352*max(abs(int(z)) for z in out[0].data)*max(abs(int(z)) for z in R.data)<2**62
        assert 352*max(abs(int(z)) for z in Z.data)*max(abs(int(z)) for z in out[1].data)<2**62
        B=(Z@out[1].T).tocsr();B.eliminate_zeros()
        assert not (B.T-out[1]@R@out[0].T).nnz
        stat.append([R.nnz,B.nnz,max(abs(int(z)) for z in B.data)])
        blocks.append(B.toarray().astype('<i8'))
    return np.stack(blocks),[q.nnz for q in out],stat


def save(path,blob,verify):
    if verify or path.is_file():
        assert gzip.decompress(path.read_bytes())==blob,path
    else:
        with path.open('xb') as f:f.write(gzip.compress(blob,compresslevel=5,mtime=0))


def main(verify):
    controls();start,cpu=perf_counter(),process_time()
    site=json.loads((WORK/'B21-site.json').read_bytes())
    d,den=four_density(site);t1=perf_counter()
    E,mix,rs=spin_data(site);t2=perf_counter()
    tests=prove_short();t3=perf_counter()
    data=E.tobytes();df=('\n'.join([str(den),*(f'{a} {b} {v}' for a,b,v in d)])+'\n').encode('ascii')
    save(WORK/'B21-spin-kernels.bin.gz',data,verify)
    save(WORK/'B21-full-density.txt.gz',df,verify)
    out=dict(spin_pair_shape=list(E.shape),mixed_Pauli_nonzeros=mix,RS_and_sewn_by_axis=rs,
             spin_payload_sha256=sha256(data).hexdigest(),density_payload_sha256=sha256(df).hexdigest(),
             density_entries=len(d),common_density_denominator=str(den),complete_short_loop_CS_checks=tests,
             CS_scalar_factor=-20*7,CS_one_axis_factor=-20,
             convention='Euclidean continuation of the A21 Witt frame, determinant -1. At both full cubic CS ends one contracts two complete free three-form lines. The conditional transverse Gaussian on the short loop reduces to a scalar form metric and one occupied-axis exterior projector on the remaining path.')
    print(record('kernels',out,verify),flush=True)
    timing('kernels',dict(four_form_density_seconds=t1-start,spin_open_kernels_seconds=t2-t1,
           independent_full_epsilon_contractions_seconds=t3-t2,wall_seconds=perf_counter()-start,cpu_seconds=process_time()-cpu),verify)


if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('--verify',action='store_true')
    main(cli.parse_args().verify)
