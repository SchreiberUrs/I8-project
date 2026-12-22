"""The two B6 quintic seeds in the archive's actual unit five-dimensional Fock frame,
and their 3+5 signed pair pole on any rank-five six-particle divisor."""
from A0010_fourfive import T,F,prod,controls
from A0010_angular import O,J,angular_vector
from A0010_verify_matrix import W
from fractions import Fraction as Q
from itertools import combinations,permutations
from collections import Counter
from hashlib import sha256
from random import Random
import numpy as np,json
import seven_arbitrary_triple as S
N=S.N
B=T.L.W.B
def coeff(l,t):
    a=lambda i,j:T.m.br(l[i],l[j])
    b=lambda i,j:T.m.br(t[i],t[j])
    edges=list(combinations(range(5),2))
    M=E=Eb=0
    for i,j in edges:
        u,v,w=[k for k in range(5) if k not in (i,j)]
        bs=b(u,v)*b(v,w)*b(w,u);av=a(u,v)*a(v,w)*a(w,u)
        E+=a(i,j)*b(i,j)**5*bs**2
        Eb+=b(i,j)*a(i,j)**5*av**2
        M+=(a(i,j)*b(i,j))**3*bs*av
    GS=N.det([[a(i,j)*b(i,j) for i in range(4)] for j in range(4)])*sum((a(i,j)*b(i,j))**2 for i,j in edges)
    return [(0,0,GS*Q(1,6)),(E,-Eb,M*Q(1,18))]
def angular(v):
    def act(v):
        out=Counter()
        for m,x in v.items():
            for i,j,sg in T.F.pairs:
                h=(1<<i)|(1<<j)
                if m&h not in (0,h):continue
                # Wedge minus its transpose, divided by two.
                sign=(-1)**sum((m>>(k+1)).bit_count() for k in (i,j))
                out[m^h]+=Q(sg*sign,2)*x
        return {k:w for k,w in out.items() if w}
    w=act(act(v));u=act(act(w))
    return {k:u.get(k,0)+w.get(k,0) for k in w.keys()|u.keys() if u.get(k,0)+w.get(k,0)}
def weights(rows):
    # Four independent residual wedges; transport by the archived real Clifford
    # maps using Gaussian pairs, retaining the three invariant coefficients.
    def cmul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
    def add(z,m,t):
        old=z.get(m,(0,0));z[m]=(old[0]+t[0],old[1]+t[1])
    w={0:(Q(1),Q(0))}
    for (i,j,s),rr in zip(T.F.pairs,rows):
        local={1<<i:(1,0),1<<j:(0,s)}
        for a,b in rr:
            out={}
            for h,c in local.items():
                for k,sp in [(i,(1,0)),(j,(0,-s))]:
                    v=cmul(c,sp);d=(a if h>>k&1 else b)*Q((-1)**((h% (1<<k)).bit_count()),2)
                    add(out,h^(1<<k),(v[0]*d,v[1]*d))
            local=out
        out={}
        for h,c in w.items():
            for k,d in local.items():
                sg=(-1)**sum((h>>(j+1)).bit_count() for j in range(8) if k>>j&1)
                v=cmul(c,d);add(out,h|k,(sg*v[0],sg*v[1]))
        w=out
    out=[]
    for z in [{0:1},{255:1},B.phi]:
        a,b=[sum(c*w.get(h,(0,0))[j] for h,c in z.items()) for j in (0,1)]
        assert not b
        out.append(a)
    return out
def canon(p,flip=False):
    g=S.orient(p,flip)
    for j in (0,2):
        s=g[:,j]@O@g[:,j+1];g[:,j]=g[:,j]/s
    assert np.array_equal(g.T@O@g,O)
    z=N.inv(g)@p;gs=[];l=[];t=[]
    for i in range(5):
        zb=T.block(z,i);a=N.ker(zb[2:])[0];b=N.ker(zb[:2])[0]
        mat=np.column_stack((a,b));mat[:,1]=mat[:,1]/N.det(mat);ext=zb@mat
        assert not any(ext[2:,0]) and not any(ext[:2,1])
        l.append(tuple(ext[:2,0]));t.append(tuple(ext[2:,1]));gs.append(mat)
    rv=T.c4.residual_vector(l,t);v=next(w for w in T.c4.dual(l,t) if T.c4.dot(rv,w))
    R=np.zeros((2,10),dtype=object);R[0,::2]=rv;R[1,1::2]=T.m.scale(v,1/T.c4.dot(rv,v))
    assert np.array_equal(R@T.little(5)@R.T,J)
    return l,t,gs,R
def pair(p,detectors,flip=False):
    # First two labels are the cut. Detector rows are already on the Q quotient.
    a,b=T.block(p,0),T.block(p,1)
    k=S.P.kernel(np.column_stack((a,-b)));assert len(k)==1
    little=[]
    for x in (k[0][:2],k[0][2:]):
        y=[0,Q(1)/x[0]] if x[0] else [-Q(1)/x[1],0]
        little.append(np.column_stack((x,y)))
    s,c=(a@little[0]).T;ss,d=(b@little[1]).T;assert np.array_equal(s,ss)
    child=np.column_stack((s,c+d,p[:,4:]));kap=c@O@d
    l,t,gs,R=canon(child,flip)
    pre=-kap**2;coords=[]
    for rows in detectors:
        raw=np.array(rows,dtype=object,copy=True)
        raw[:,:2]=raw[:,:2]@little[0];raw[:,2:4]=raw[:,2:4]@little[1]
        dd=raw[:,0]-raw[:,2];h=next((i for i,v in enumerate(dd) if v),None)
        if h is None:return [0,0]
        pre*=(-1)**h*dd[h];small=[]
        for i,row in enumerate(raw):
            if i==h:continue
            w=row-raw[h]*(dd[i]/dd[h]);u=np.concatenate(([w[0],w[1]+w[3]],w[4:]))
            assert not any(child@T.little(5)@u)
            u=np.concatenate([u[2*j:2*j+2]@g for j,g in enumerate(gs)])
            small.append(u@T.little(5)@R.T@(-J))
        coords.append(small)
    degree=len(coords[0]);assert all(len(q)==degree for q in coords)
    ww=weights(coords);out=[pre*Q(4)**(degree-1)*sum(v*c for v,c in zip(col,ww)) for col in coeff(l,t)]
    for j,v in enumerate(out):
        if isinstance(v,S.Elem):assert not v.b;out[j]=v.a
    return out
def fixture(seed):
    l,t=T.m.frame(5,seed);L=T.four(l,t)
    g=np.array([[1,1],[1,2]],dtype=object);s,c=(L[:,:2]@g).T
    a=angular_vector(s,(2,-3,5,-1));assert a@O@c
    p=np.column_stack((s,a,s,c-a,L[:,2:]));Jl=T.little(6)
    assert not np.any(p@Jl@p.T) and all(not x[:,0]@O@x[:,1] for x in np.hsplit(p,6))
    assert len(S.P.rref([[q[i,j] for i,j in combinations(range(4),2)] for q in [z@J@z.T for z in np.hsplit(p,6)]])[1])==5
    rng=Random(2901+seed);ker=S.P.kernel(p@Jl);records=[]
    for d in (1,2,3):
        rows=[[np.array([rng.randint(-4,4) for _ in ker],dtype=object)@ker for _ in range(d)] for _ in range(4)]
        v=pair(p,rows);w=pair(p,rows,True);assert v==w,(d,v,w)
        for rr in rows:
            for i,z in enumerate(rr):rr[i]=z+Q(3,7)*p[i%4]
        assert v==pair(p,rows)
        records.append(list(map(str,v)))
    return records
def main():
    controls();l=[(7,0),(0,7),(6,-2),(-2,3),(-3,-6)]
    t=[tuple((1 if i<2 else -1)*v for v in u) for i,u in enumerate(l)]
    c=coeff(l,t);assert not any(c[0])
    pol={0:c[1][0],255:c[1][1],**{k:v*c[1][2] for k,v in B.phi.items()}}
    assert not angular(pol)
    a0=angular({0:1});a8=angular({255:1});a4=angular(B.phi)
    assert (a0[0],a8[0],a4[0])==(Q(3,2),Q(-3,2),-54)
    rec={str(s):fixture(s) for s in (132,137)}
    assert all(any(Q(v[i]) for v in rr) for rr in rec.values() for i in (0,1))
    names=[W/'A0011_quintic_cut.py',W.parents[1]/'two-loop-B/work/B6_quintic_seeds.py',*[T.P.root/n for n in ['seven_arbitrary_triple.py','seven_six_dimensional_triple_map.py','six_cayley_reconstruction.py','spin7_trace_fibre.py']]]
    return dict(cut_reads=rec,projection_empty_full_archive_phi=list(map(str,[a0[0],a8[0],a4[0]])),
                sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in names})
if __name__=='__main__':print(json.dumps(main(),indent=1))
