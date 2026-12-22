"""Physical binary and sewn source on ordinary Fourier products with exactly five distinct neutral waves."""
from clebsch_fourier_margin import np,ordered_words,upper_graphs,evaluate,determinant
from clebsch_jet_probe import hc,source_graphs
from clebsch_upper_projection import Projection,pivots,pf,gz
from clebsch_fourier_exact import system,flint_types
from collections import Counter,defaultdict
from itertools import combinations,product
from functools import cache
from math import factorial,prod,gcd,lcm
from fractions import Fraction as Q
from time import monotonic
from hashlib import sha256
import json,sys
P=1009
unit=np.eye(4,dtype=np.int64)
@cache
def symbols(n=5):
    vec=[(i,) for i in range(n)]+list(combinations(range(n),2))
    labels=[];lk={};t=np.zeros((n,len(vec),len(vec)),np.int16);d=np.zeros((n,n),np.int16)
    for s,j,k in product(range(n),range(len(vec)),range(len(vec))):
        co=Counter()
        for u,v in product(vec[j],vec[k]):
            if len({s,u,v})==3:co[min(u,v),max(u,v)]+=1 if u<v else -1
        c=tuple(sorted((u,v,w) for (u,v),w in co.items() if w))
        if not c:continue
        sign=1 if c[0][2]>0 else -1;key=('T',s,tuple((u,v,w*sign) for u,v,w in c))
        if key not in lk:labels.append(key);lk[key]=len(labels)
        t[s,j,k]=sign*lk[key]
    for i,j in combinations(range(n),2):
        labels.append(('D',i,j));d[i,j]=d[j,i]=len(labels)
    return vec,labels,t,d
def compile_pattern(pat):
    vec,labels,t,d=symbols(len(pat));G=upper_graphs();cc=defaultdict(Counter)
    for i,j in combinations(range(len(pat)),2):
        p=list(pat);p[i]-=1;p[j]-=1;l=np.array(ordered_words(tuple(p)),np.int16)
        for h,sign in ((i,-1),(j,-1),(vec.index((i,j)),1)):
            pp=np.column_stack((l,np.full(len(l),h)));z=[t[pp[:,s,None],pp[:,G[:,s,0]],pp[:,G[:,s,1]]] for s in range(6)]
            rr,gg=np.nonzero(np.logical_and.reduce([v!=0 for v in z]))
            if not len(gg):continue
            F=np.column_stack([v[rr,gg] for v in z]+[np.full(len(rr),d[i,j])]);ss=np.sign(F).prod(axis=1)*sign
            keys=np.sort(abs(F),axis=1)
            for g,k,s in zip(gg,keys,ss):cc[tuple(map(int,k))][int(g)]+=int(s)
    keys=[];mat=[]
    for k,c in cc.items():
        live=[(g,v) for g,v in c.items() if v]
        if live:
            ix=len(keys);keys.append(k);mat.extend((g,ix,v) for g,v in live)
    return np.array(keys,np.int32),np.array(sorted(mat),np.int64)
def frame(i):
    rng=np.random.default_rng(37831+73*i)
    h=np.vstack((unit,rng.choice([-3,-2,-1,1,2,3],4)))
    while True:
        a=rng.integers(-2,3,(5,4));u=np.array([[int(k[x]*v[y]-k[y]*v[x]) for x,y in combinations(range(4),2)] for k,v in zip(h,a)],np.int64)
        if len(pivots(u,P)[0])==5:return h,a
def features(h,a):
    vec,L,_,_=symbols(len(h))
    raw={(s,i,j):determinant(tuple(tuple(map(int,v)) for v in (h[s],a[s],h[i],h[j]))) for s in range(len(h)) for i,j in combinations(range(len(h)),2) if s not in (i,j)}
    return [sum(w*raw[i,l,r] for l,r,w in j) if tag=='T' else determinant(tuple(tuple(map(int,v)) for v in (h[i],a[i],h[j],a[j]))) for tag,i,j in L]
def sewn(pat,V,prime=0):
    vec,L,Ts,Ds=symbols(len(pat));w=np.array(ordered_words(tuple(pat)),np.int16)
    S,W=source_graphs();left=(0,1,3,4,5,6);Y=np.zeros(len(V),dtype=object)
    for start in range(0,len(V),12):
        val=np.column_stack((np.zeros(min(12,len(V)-start),np.int64),V[start:start+12]))
        t=val[:,abs(Ts[:,:len(pat),:len(pat)])]*np.sign(Ts[:,:len(pat),:len(pat)]);d=val[:,Ds];y=np.zeros(len(val),np.int64)
        for g,c in zip(S,W):
            if not c:continue
            z=d[:,w[:,2],w[:,7]].copy()
            for k,s in enumerate(left):
                z*=t[:,w[:,s],w[:,g[2*k]],w[:,g[2*k+1]]]
                if prime:z%=prime
            u=z.sum(axis=1);y=(y+c*u)%prime if prime else y+c*u
        if not prime:assert int(abs(d).max())*int(abs(t).max())**6*len(w)*sum(map(abs,W))<2**63
        Y[start:start+len(val)]=y
    return Y
def run(n,pat,save):
    st=monotonic();keys,mat=compile_pattern(pat);V=np.array([features(*frame(i)) for i in range(n)],np.int64)
    A=evaluate(keys,mat,V);Y=sewn(pat,V)
    T=system(A.astype(object),Y);pr=Projection(P);b,u=pr.project(A);r=pivots(np.column_stack((b,u,np.asarray(Y%P,np.int64))),P)[0]
    print('five ordinary species',pat,'rows',n,'features',len(keys),'raw',len(pivots(A,P)[0]),'projected',len(r),'adds',430 in r,'seconds',round(monotonic()-st,1),flush=True)
    if not save:return
    name='five-ordinary-'+''.join(map(str,pat))
    np.savez_compressed(hc.HERE/(name+'.npz'),binary=A,source80=np.asarray(Y,np.int64))
    if 430 not in r:return
    M=np.asarray(T%P,np.int64);c=pivots(M,P)[0];rows=pivots(M[:,c].T,P)[0];Z,R=flint_types()
    q=R(Z(T[rows][:,c].tolist()).transpose()).solve(R(Z([[80*int(j==375)] for j in c])),algorithm='dixon')
    num,de=q.numer_denom();de=int(de);ws=[int(num[i,0]) for i in range(len(rows))]
    assert all(sum(w*T[r,j] for r,w in zip(rows,ws))==80*de*int(j==375) for j in range(376))
    z=dict(pattern=pat,samples=n,support=[r for r in rows if r<n],numerators=[str(w) for r,w in zip(rows,ws) if r<n],
           auxiliary_rows=[r-n for r in rows if r>=n],auxiliary_numerators=[str(w) for r,w in zip(rows,ws) if r>=n],
           denominator=str(de),frames={str(r):[m.tolist() for m in frame(r)] for r in rows if r<n},pinned={p.name:s for p,s in hc.PINS.items()})
    (hc.HERE/(name+'-normalized.json')).write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print('exact normalized five-species rule',len(z['support']),'denominator digits',len(str(de)),'seconds',round(monotonic()-st,1),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),tuple(map(int,sys.argv[2])), '--save' in sys.argv)
