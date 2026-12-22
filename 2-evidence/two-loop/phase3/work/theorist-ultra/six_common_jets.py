"""Two independent exceptional polarization representatives against six common copies."""
from clebsch_jet_probe import np,hc,inds,cuts,lookup,pairs,dual,sgn,dense
from shear_dag import evaluate
from clebsch_upper_projection import Projection,pivots,pf,gz
from clebsch_fourier_exact import system,flint_types
from lagrangian_exact_detector import primes
from math import comb
from time import monotonic
import json,sys
def raw(n,first):
    rng=np.random.default_rng(78517+79*first);S={I:rng.integers(-1,2,(3,n),np.int64) for d in range(1,8) for I in inds(d)};D=[]
    for d in range(7):
        z=np.zeros((4,n,len(inds(d)),6),np.int64)
        for j,I in enumerate(inds(d)):
            for l,(a,b) in enumerate(pairs):
                for t in (0,1,2):
                    if b==t:z[t,:,j,dual[l]]=int(sgn[l])*S[tuple(sorted(I+(a,)))][t]
                    if a==t:z[t,:,j,dual[l]]=-int(sgn[l])*S[tuple(sorted(I+(b,)))][t]
        D.append(z)
    return D
def mod(D,p):
    R={}
    for d in range(2,7):
        v=np.zeros((4,D[0].shape[1],len(inds(d))),np.int64)
        for j,I in enumerate(inds(d)):
            for x,y,m in cuts(I):
                if x and y:
                    a=D[len(x)][:,:,lookup(len(x))[x]];b=D[len(y)][:,:,lookup(len(y))[y]]
                    for i,h,l in ((0,1,1),(0,2,2),(1,2,3)):
                        v[l,:,j]+=m*(a[i]*b[h][:,dual]*sgn).sum(axis=1)
        R[d]=np.stack([dense(z%p,d) for z in v]).astype(float)
    splits=[[(0,0)],[(0,1),(1,0)],[(0,2),(2,0)],[(0,3),(3,0),(1,2),(2,1)]]
    a,y=evaluate([z%p for z in D],p,splits,proper_roots=R);return np.concatenate((a,y[:,:,None]),axis=-1)
def run(n,save):
    k=3
    st=monotonic();P=1009;D=[raw(min(12,n-i),i) for i in range(0,n,12)];a=np.concatenate([mod(q,P) for q in D],axis=1)
    pr=Projection(P);star=np.array([pf(x,P) for x in gz('local-data')['particular']],np.int64)
    for i in range(1,k+1):
        t=a[i];assert np.array_equal(80*(t[:,:-1]@star%P)%P,t[:,-1]);b,u=pr.project(t[:,:-1]);c=pivots(np.column_stack((b,u,t[:,-1])),P)[0]
        print('six common representatives, Fourier tag',i,'raw',len(pivots(t[:,:-1],P)[0]),'with source',len(c),'normalizes',430 in c,'seconds',round(monotonic()-st,1),flush=True)
    if not save:return
    np.savez_compressed(hc.HERE/'six-common-jets-1009.npz',table=a.astype(np.uint16))
    from clebsch_jet_probe import source_graphs
    bound=56*6*4**12*max(31,sum(map(abs,source_graphs()[1])));M=1;t=np.zeros_like(a[k],dtype=object);used=[]
    for p in primes():
        x=np.vstack([mod(q,p)[k] for q in D]);t+=M*np.asarray((x-np.asarray(t%p,np.int64))*pow(M,-1,p)%p,dtype=object);M*=p;used.append(p)
        if M>2*bound:break
    t=np.where(2*t>M,t-M,t);assert np.array_equal(np.asarray(t%P,np.int64),a[k]) and int(abs(t).max())<=bound
    T=system(t[:,:-1],t[:,-1]);m=np.asarray(T%P,np.int64);c=pivots(m,P)[0];n0=len(t);priority=np.r_[np.arange(n0,len(T)),np.arange(n0)];r=priority[pivots(m[priority][:,c].T,P)[0]].tolist();Z,F=flint_types();adds=375 in c
    if adds:v=F(Z(T[r][:,c].tolist()).transpose()).solve(F(Z([[80*int(j==375)] for j in c])),algorithm='dixon')
    else:v=F(Z(T[r][:,c].tolist())).solve(F(Z([[int(T[i,-1])] for i in r])),algorithm='dixon')
    u,de=v.numer_denom();w=[int(u[i,0]) for i in range(len(r))];de=int(de)
    if adds:assert all(sum(x*T[i,j] for x,i in zip(w,r))==80*de*int(j==375) for j in range(376))
    else:assert all(sum(x*row[j] for j,x in zip(c,w))==de*row[-1] for row in T)
    z=dict(samples=n,colors=[6,1,1],adds=adds,columns=c,rows=r,numerators=list(map(str,w)),denominator=str(de),CRT_primes=used,pins={p.name:h for p,h in hc.PINS.items()})
    (hc.HERE/'six-common-jets-exact.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print('rational comparison',adds,len(c),'denominator digits',len(str(de)),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),'--save' in sys.argv)
