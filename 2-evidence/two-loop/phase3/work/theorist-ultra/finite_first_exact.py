"""Rational first Hamiltonian response of explicit finite, initially ten-Killing, Fourier backgrounds."""
from mixed_base_fourier_variation import np,P,hc,Projection,pivots,pairs,dual,sgn,inds
from shear_dag import evaluate
from double_poisson_slice import specs
from clebsch_jet_probe import cuts
from clebsch_fourier_exact import system,flint_types
from lagrangian_exact_detector import primes
from collections import defaultdict,Counter
from math import prod
from random import Random
from time import monotonic
from hashlib import sha256
import json,sys
sys.set_int_max_str_digits(0)
W=(-1,-1,1,1)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def productp(a,b):
    z=defaultdict(int)
    for k,v in a.items():
        for l,c in b.items():z[add(k,l)]+=v*c
    return {k:v for k,v in z.items() if v}
def sumps(a,b,c=1):
    z=defaultdict(int,a)
    for k,v in b.items():z[k]+=c*v
    return {k:v for k,v in z.items() if v}
def modes(it):
    rng=Random(39929+241*it);sc=[];factors=[];meta=[]
    for side,pattern in enumerate(((1,0),(1,1,0))):
        q=[];parameters=[]
        for t in pattern:
            while True:
                x=rng.choice([-5,-4,-3,-2,-1,1,2,3,4,5]);k=[0]*4;k[side]=t-x;k[side+2]=x;k=tuple(k)
                if all(k not in a for a in q):break
            v=rng.choice([-3,-2,-1,1,2,3]);q.append({k:v});parameters.append([t,x,v])
        meta.append(parameters);factors.append(q);sc.append(dict(pair for a in q for pair in a.items()))
    A,T=sc;gamma=rng.choice([-2,-1,1,2]);lam=rng.choice([-2,-1,1,2])
    S=sumps(A,productp(factors[0][-1],T),gamma);G=sumps(T,productp(S,productp(T,T)),lam)
    return S,G,(meta,gamma,lam)
def dseries(P0,n,first):
    r=[]
    for i in range(first,first+n):
        s,g,_=modes(i);r.append((s,g))
    z=[]
    for side in (0,1):
        terms=[v[side] for v in r];kmax=max(len(t) for t in terms);p=np.zeros((n,kmax,4),np.int64);c=np.zeros((n,kmax),np.int64)
        for i,t in enumerate(terms):
            for j,(h,v) in enumerate(t.items()):p[i,j]=h;c[i,j]=v
        poly=[]
        for t in (0,1):
            val=c if not t else c*p.sum(axis=2);k=p if not t else p+np.array(W)
            V={():val.astype(object) if not P0 else val%P0}
            for d in range(1,8):
                for H in inds(d):
                    v=V[H[:-1]]*k[:,:,H[-1]]
                    V[H]=v%P0 if P0 else v
            poly.append({H:a.sum(axis=1) for H,a in V.items() if H})
        z.append(poly)
    return z
def raw(n,first):
    a,b=dseries(0,n,first);out=[]
    for d in range(7):
        q=np.zeros((2,n,len(inds(d)),6),dtype=object)
        for h,I in enumerate(inds(d)):
            for X,Y,m in cuts(I):
                xx=[tuple(sorted(X+(j,))) for j in range(4)];yy=[tuple(sorted(Y+(j,))) for j in range(4)]
                for k,(i,j) in enumerate(pairs):
                    v=int(sgn[k])*m
                    for t,u in ((0,0),(0,1),(1,0)):
                        q[t+u,:,h,dual[k]]+=v*(a[t][xx[i]]*b[u][yy[j]]-a[t][xx[j]]*b[u][yy[i]])
        out.append(q)
    return out
def bound(D):
    m=[[max(1,int(abs(q[r]).max())) for q in D] for r in (0,1)];ga,gl,gr=specs()
    def ctl(row,end):
        ds,r=row;ds=list(ds)+[r]+([0] if end else []);c=4**(2*len(row[0]))*(6 if end else 1)
        return c*prod(m[0][i] for i in ds),c*sum(prod(m[int(v==j)][i] for v,i in enumerate(ds)) for j in range(len(ds)))
    sm,sl=ctl(gl,False);return max(max(ctl(r,True)[1] for r in ga),6*sum(w*(sm*ctl(r,False)[1]+sl*ctl(r,False)[0]) for r,w in gr.items()))
def mod(D,p):
    a,y=evaluate([np.asarray(q%p,np.int64) for q in D],p)
    return np.column_stack((a[1],y[1]))
def run(n,save,quick):
    st=monotonic();D=[raw(min(12,n-i),i) for i in range(0,n,12)];b=max(map(bound,D));print('group bound bits',b.bit_length(),'raw seconds',round(monotonic()-st,1),flush=True)
    m=np.vstack([mod(q,P) for q in D]);proj=Projection(P);z,u=proj.project(m[:,:-1]);cols=pivots(np.column_stack((z,u,m[:,-1])),P)[0]
    print('finite integral first-variation sample',n,'rank',len(cols),'independent source',430 in cols,flush=True)
    if quick or 430 not in cols:return
    v=np.zeros((n,788),dtype=object);M=1;used=[]
    for p in primes():
        z=np.vstack([mod(q,p) for q in D]);v+=M*np.asarray((z-np.asarray(v%p,np.int64))*pow(M,-1,p)%p,dtype=object);M*=p;used.append(p)
        print('first variation CRT',M.bit_length(),'bits',round(monotonic()-st,1),flush=True)
        if M>2*b:break
    v=np.where(2*v>M,v-M,v);assert int(abs(v).max())<=b and np.array_equal(np.asarray(v%P,np.int64),m)
    if save:np.savez_compressed(hc.HERE/'finite-first-variation-integers.npz',binary_source80=v.astype('S'),CRT_primes=np.asarray(used),row_bound=str(b))
    T=system(v[:,:-1],v[:,-1]);red=np.asarray(T%P,np.int64);c=pivots(red,P)[0];rows=pivots(red[:,c].T,P)[0];assert 375 in c
    Z,R=flint_types();q=R(Z(T[rows][:,c].tolist()).transpose()).solve(R(Z([[80*int(j==375)] for j in c])),algorithm='dixon');nu,de=q.numer_denom();de=int(de);w=[int(nu[i,0]) for i in range(len(rows))]
    assert all(sum(a*T[k,j] for k,a in zip(rows,w))==80*de*int(j==375) for j in range(376))
    r=dict(samples=n,support=[j for j,a in zip(rows,w) if j<n and a],numerators=[str(a) for j,a in zip(rows,w) if j<n and a],auxiliary_rows=[j-n for j,a in zip(rows,w) if j>=n and a],auxiliary_numerators=[str(a) for j,a in zip(rows,w) if j>=n and a],denominator=str(de),CRT_primes=used,row_bound=str(b),all_columns_checked=376,inputs={p.name:v for p,v in hc.PINS.items()})
    if save:(hc.HERE/'finite-first-variation-exact.json').write_text(json.dumps(r,indent=2)+'\n',encoding='utf-8')
    print('exact first-shear-variation normalization',len(r['support']),'finite backgrounds',len(str(de)),'denominator digits','seconds',round(monotonic()-st,1),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),'--save' in sys.argv,'--probe' in sys.argv)



