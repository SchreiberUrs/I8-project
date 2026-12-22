"""Spin7 boundary equations directly on polynomial five-plane contacts."""
from math import prod
from itertools import combinations
import sys,json,numpy as np
import five_angular_frames as K
import five_angular_fibre as E
import five_odd_jet as O
import geometric_trace_map as M
import geometric_flag_basis as F
from three_dimensional_trace import edges,tri,Ei,Ti
root=F.root;js=np.array([K.JR[i,j] for i,j in E.pairs],dtype=np.int64)
def projected(L,R,p):
    ts=[];s=None
    for a,b in E.pairs:
        Z=np.vstack((L,R[[a,b]]));B=K.blocks(Z,p);D=K.pfdual(B,p)
        T=np.einsum('ijab,kab->ijk',D,B)%p
        ts.append([T[z] for z in tri])
        if s is None:
            A=B[:,None,:4,:4]+B[None,:,:4,:4];sr=(A[:,:,0,1]*A[:,:,2,3]-A[:,:,0,2]*A[:,:,1,3]+A[:,:,0,3]*A[:,:,1,2])%p
            s=np.array([sr[z] for z in edges],dtype=np.int64)
    raw=np.array(ts).T
    t=(raw-(raw@js%p*pow(2,-1,p)%p)[:,None]*js)%p
    assert not np.any(t@js%p)
    for a,b in edges:assert not np.any(sum(t[i] for i,z in enumerate(tri) if a in z and b in z)%p)
    return s,raw,t
def mats(t,p):
    T=np.zeros((len(t),4,4),dtype=np.int64)
    for k,(a,b) in enumerate(E.pairs):T[:,a,b]=t[:,k];T[:,b,a]=-t[:,k]
    V=T[:,None]@K.JR@T[None,:]%p
    return (V-V.swapaxes(0,1))%p
def star(s,A):
    C=tuple(sorted(set(range(6))-set(A)))
    li=[[int(s[Ei[z]]) for z in combinations(t,2)] for t in (A,C)];m=sum(li[0])
    return 2*sum(prod(z) for z in li)-m*sum(a*b for z in li for a,b in combinations(z,2)),m
def wave(recs,op,s,raw,t,p):
    su=[];mid=[];adj1=[];adj3=[]
    q=op['q2'];tr=q@js%p;tp=q@t.T%p
    V=mats(t,p);us=[]
    for b in (1,3):
        h=op[f'q{b}'];h=h if b==1 else h@K.JR%p
        ux=np.einsum('ia,klab,ib->ikl',h,V,h)%p;us.append(ux)
    for rec in recs:
        i=rec['i']
        for ee,tt in rec['tabs']:
            c=np.ones(720,dtype=np.int64)
            for a in ee:c=c*s[F.maps[tuple(a)]]%p
            if not i:su.append(int(c.sum()%p))
            if i>=0:
                vals=c[None,:]
                for z in tt:vals=vals*tp[:,F.maps[tuple(z)]]%p
                mid.append(vals.sum(axis=1)%p*powarr(tr,4-i,p)%p)
            else:
                mr=[F.maps[tuple(v)] for v in tt]
                for out,v in zip((adj1,adj3),us):
                    out.append(((v[:,mr[0],mr[1]]*v[:,mr[2],mr[3]]%p*c[None,:])%p).sum(axis=1)%p)
    blocks=[np.array(su)[None,:],np.stack(adj1,axis=1),np.stack(mid,axis=1),np.stack(adj3,axis=1),np.array(su)[None,:]]
    out=np.zeros((177,sum(z.shape[1] for z in blocks)+1),dtype=np.int64)
    j=k=0
    for m in blocks:
        a,b=m.shape;out[j:j+a,k:k+b]=m;k+=b;j+=a
    for i,A in enumerate(tri[:10]):
        assert A[0]==0
        coeff,m=star(s,A);coef=coeff*pow(m%p,-1,p)%p
        c=tuple(sorted(set(range(6))-set(A)))
        for z in (i,Ti[c]):out[36:141,-1]=(out[36:141,-1]-coef*pow(2,-1,p)%p*powarr(q@raw[z]%p,4,p))%p
    return out
def powarr(x,d,p):
    v=np.ones_like(x)
    for _ in range(d):v=v*x%p
    return v
def main(p):
    recs=json.loads((root/'five-pure-bose.json').read_text());op=np.load(root/f'five-angular-fibre-{p}.npz')
    mats=[];full=[];seeds=[]
    for seed in range(210,260):
        try:
            u=K.init(seed,p);L,R=K.at(u,0,p);w=wave(recs,op,*projected(L,R,p),p)
        except (AssertionError,ValueError):continue
        mats.append(op['D0']@w%p);full.append(w);seeds.append(seed)
        if len(mats)==10:break
    A=np.vstack(mats);_,cc,rr=M.rr(A,p)
    _,fc,_=M.rr(np.vstack(full)[:,:-1],p)
    print('raw',A.shape,'physical contact rank',len(fc),'geometric defect augmented rank',len(cc),'rhs pivot',A.shape[1]-1 in cc,flush=True)
    (root/f'five-pure-angular-{p}.json').write_text(json.dumps(dict(seeds=seeds,total=A.shape[1]-1,phys_pivots=fc,defect_pivots=cc,selected=rr),indent=1))
if __name__=='__main__':main(int(sys.argv[1]))
