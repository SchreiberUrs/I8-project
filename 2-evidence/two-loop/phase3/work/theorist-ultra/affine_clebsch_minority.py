"""Cubic response of simple spectra dF wedge (e0 + lambda dG), including a fixed second exponential."""
from clebsch_jet_probe import np,inds,cuts,lookup,pairs,sgn,dual,source_graphs,upper_graphs,plan_function,hc
from shear_dag import evaluate
from clebsch_upper_projection import Projection,pivots,pf,gz
from clebsch_fourier_exact import system,flint_types
from lagrangian_exact_detector import primes
from math import comb,prod
from itertools import product
from time import monotonic
import json,sys
def make(n,first,kind,K):
    rng=np.random.default_rng(328811+193*first);one=tuple(int(j==1) for j in range(4))
    f={I:rng.integers(-1,2,n,np.int64) for d in range(1,8) for I in inds(d)}
    g={I:(int(all(i==1 for i in I)) if kind=='exp' else rng.integers(-1,2,n,np.int64)) for d in range(1,8) for I in inds(d)}
    if kind=='composite':
        from composite_clebsch_scalar import jet
        g=jet(f,rng)
    if kind in ('scalar','mixed'):
        for I in g:
            v=g[I] if kind=='mixed' and all(i<=1 for i in I) else 0
            if 1 in I and len(I)>1:
                J=list(I);J.remove(1);v=v+I.count(1)*f[tuple(J)]
            g[I]=v
    if kind=='plane':
        g={I:(v if all(i<=1 for i in I) else 0) for I,v in g.items()}
    if kind=='line':
        gd=[rng.integers(-2,3,n,np.int64) for j in range(8)]
        g={I:(gd[d] if all(i==1 for i in I) else 0) for d in range(1,8) for I in inds(d)}
    D=[]
    for d in range(7):
        a=np.zeros((K+1,n,len(inds(d)),6),np.int64)
        for j,I in enumerate(inds(d)):
            for l,(x,y) in enumerate(pairs):
                if x==0:a[0,:,j,dual[l]]=-int(sgn[l])*f[tuple(sorted(I+(y,)))]
            for X,Y,m in cuts(I):
                xx=[tuple(sorted(X+(h,))) for h in range(4)];yy=[tuple(sorted(Y+(h,))) for h in range(4)]
                for l,(x,y) in enumerate(pairs):
                    a[1,:,j,dual[l]]+=int(sgn[l])*m*(f[xx[x]]*g[yy[y]]-f[xx[y]]*g[yy[x]])
        D.append(a)
    return D
def mod(q,p):
    a,y=evaluate([x%p for x in q],p);return np.concatenate((a,y[:,:,None]),axis=-1)
def run(n,kind,K,save):
    st=monotonic();P=1009;D=[make(min(12,n-i),i,kind,K) for i in range(0,n,12)];a=np.concatenate([mod(q,P) for q in D],axis=1)
    pr=Projection(P);star=np.asarray([pf(x,P) for x in gz('local-data')['particular']],np.int64);ok=[]
    for j in range(1,K+1):
        m=a[j];assert np.array_equal((m[:,:-1]@star%P)*80%P,m[:,-1]);b,u=pr.project(m[:,:-1]);c=pivots(np.column_stack((b,u,m[:,-1])),P)[0]
        print(kind,'order',j,'raw and projected ranks',len(pivots(m[:,:-1],P)[0]),len(c),'source adds',430 in c,'seconds',round(monotonic()-st,1),flush=True)
        if 430 in c:ok.append(j)
    if not save or not ok:return
    j=min(ok);p0=[tuple(g) for g in upper_graphs().reshape(-1,12)];S,W=source_graphs();max1=max(int(abs(x[1]).max()) for q in D for x in q);max0=max(int(abs(x[0]).max()) for q in D for x in q);bound=comb(8,j)*max0**(8-j)*(max1**j)*4**12*6*max(1,sum(map(abs,W)))
    V=np.zeros_like(a[j],dtype=object);M=1;used=[]
    for p in primes():
        x=np.vstack([mod(q,p)[j] for q in D]);V+=M*np.asarray((x-np.asarray(V%p,np.int64))*pow(M,-1,p)%p,dtype=object);M*=p;used.append(p)
        if M>2*bound:break
    V=np.where(2*V>M,V-M,V);assert np.array_equal(np.asarray(V%P,np.int64),a[j]) and int(abs(V).max())<=bound
    T=system(V[:,:-1],V[:,-1]);z=np.asarray(T%P,np.int64);cols=pivots(z,P)[0];prior=np.r_[np.arange(n,len(T)),np.arange(n)];rows=prior[pivots(z[prior][:,cols].T,P)[0]].tolist();Z,R=flint_types()
    s=R(Z(T[rows][:,cols].tolist()).transpose()).solve(R(Z([[80*int(c==375)] for c in cols])),algorithm='dixon')
    num,de=s.numer_denom();de=int(de);w=[int(num[i,0]) for i in range(len(rows))]
    assert all(sum(v*T[r,h] for v,r in zip(w,rows))==80*de*int(h==375) for h in range(376))
    z=dict(samples=n,mode=kind,order=j,seed='328811+193*first in blocks of 12',support=[r for r,v in zip(rows,w) if r<n and v],numerators=[str(v) for r,v in zip(rows,w) if r<n and v],auxiliary=[r-n for r,v in zip(rows,w) if r>=n and v],auxiliary_numerators=[str(v) for r,v in zip(rows,w) if r>=n and v],denominator=str(de),CRT_primes=used,integer_bound=str(bound),columns_checked=376,pins={p.name:s for p,s in hc.PINS.items()})
    (hc.HERE/('affine-clebsch-'+kind+'-exact.json')).write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print('exact normalized',kind,'order',j,'jets',len(z['support']),'denominator digits',len(str(de)),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),sys.argv[2],int(sys.argv[3]),'--save' in sys.argv)






