"""Physical proper Leibniz binary for unrestricted closed neutrals, independent of the undifferentiated potential."""
from clebsch_jet_probe import np,inds,lookup,cuts,sgn,dual,pairs,Jets,dense,source_graphs,upper_graphs,hc
from double_poisson_slice import add,expo,raw as simple,sample_rows
from heavenly_detector import raw as heavenly
from clebsch_upper_projection import Projection,pivots,pf,gz
from math import prod
from time import monotonic
import json,sys
def proper(R,p):
    J=object.__new__(Jets);J.n=len(R[0]);J.prime=p;J.tensor={};J.end={};J.components=[{} for _ in range(6)]
    R=[np.asarray(z%p if p else z,dtype=np.int64) for z in R]
    for d,t in enumerate(R):
        if 1<=d<=5:
            k=np.zeros((J.n,4,4)+(4,)*d,dtype=float)
            for j,(a,b) in enumerate(pairs):
                v=dense(t[:,:,j],d);k[:,a,b]=v;k[:,b,a]=(-v)%p if p else -v
            J.tensor[d]=k
        if d>=2:
            e=np.zeros(t.shape[:2],np.int64)
            for k,I in enumerate(inds(d)):
                for X,Y,m in cuts(I):
                    if X and Y:
                        a=R[len(X)][:,lookup(len(X))[X]];b=R[len(Y)][:,lookup(len(Y))[Y]]
                        e[:,k]+=m*(a*b[:,dual]*sgn).sum(axis=1)
            assert p or not np.any(e%2)
            J.end[d]=dense(e%p*pow(2,-1,p)%p if p else e//2,d).astype(float)
            for j in range(6):J.components[j][d]=dense(t[:,:,j],d).astype(float)
    G=upper_graphs().reshape(-1,12);A=np.array([J.value(g,J.end) for g in G]).T
    S,W=source_graphs();left=np.array([J.value(S[0][:4],q) for q in J.components]).T;y=np.zeros(J.n,np.int64)
    for w,g in zip(W,S):
        if w:
            right=np.array([J.value([i-3 for i in g[4:]],q) for q in J.components]).T
            z=(left*right[:,dual]*sgn).sum(axis=1)
            if p:y=(y+(w%p)*(z%p))%p
            else:y+=w*z
    return np.column_stack((A,y))

def generic(n,first,kind):
    rng=np.random.default_rng(28673+113*first)
    D={I:rng.integers(-2,3,(n,4),dtype=np.int64) for d in range(1,9) for I in inds(d)};out=[]
    for d in range(7):
        z=np.zeros((n,len(inds(d)),6),np.int64)
        for k,I in enumerate(inds(d)):
            for j,(a,b) in enumerate(pairs):
                if kind=='mixed':
                    if a%2!=b%2:z[:,k,dual[j]]=int(sgn[j])*(1 if a%2==0 else -1)*D[tuple(sorted(I+(a,b)))][:,0]
                elif kind=='rank3':
                    if 3 not in I:z[:,k,dual[j]]=int(sgn[j])*(D[tuple(sorted(I+(a,)))][:,b]-(D[tuple(sorted(I+(b,)))][:,a] if b!=3 else 0))
                else:raise ValueError(kind)
        out.append(z)
    return out

def run(n,kinds,save):
    p=1009;pr=Projection(p);star=np.array([pf(t,p) for t in gz('local-data')['particular']],np.int64);cc=[];st=monotonic()
    for kind in kinds:
        vals=[]
        for i in range(0,n,12):
            N=min(12,n-i)
            if kind in ('heavenly','simple'):R=(heavenly if kind=='heavenly' else simple)(sample_rows(N,i))
            elif kind=='volume':
                from rank_three_volume import raw
                R=raw(N,i)
            else:R=generic(N,i,kind)
            a=proper(R,p);assert np.array_equal(80*(a[:,:-1]@star%p)%p,a[:,-1]);vals.append(a)
        a=np.vstack(vals);b,u=pr.project(a[:,:-1]);m=np.column_stack((b,u,a[:,-1]));cc.append(m)
        if save:np.savez_compressed(hc.HERE/('proper-'+kind+'-1009.npz'),table=a.astype(np.uint16))
        for z in (m,np.vstack(cc)):
            k=pivots(z,p)[0];print(kind,'rows',len(z),'raw rank',len(pivots(a[:,:-1],p)[0]),'comparison rank',len(k),'independent',430 in k,'time',round(monotonic()-st,1),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),[k for k in sys.argv[2:] if k!='--save'],'--save' in sys.argv)
