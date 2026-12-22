"""Ordinary Bose-polarized products at a fixed six-frequency tuple with five projective directions."""
from five_wave_ordinary import np,hc,ordered_words,upper_graphs,source_graphs,pivots,Projection,pf,gz,evaluate,system,flint_types,determinant
from itertools import product,combinations
from functools import cache
from collections import Counter,defaultdict
from math import gcd,prod,factorial
from time import monotonic
from hashlib import sha256
import json,sys
def det(*q):return determinant(tuple(tuple(map(int,v)) for v in q))
class Family:
    def __init__(self,H):
        self.H=H=np.array(H,np.int64);N=len(H);ext=np.vstack((H,[H[i]+H[j] for i,j in combinations(range(N),2)]));self.S=len(ext)
        self.labels=[];ix={};self.t=np.zeros((N,len(ext),len(ext)),np.int16);self.scale=self.t.copy();self.d=np.zeros((N,N),np.int16);self.ext=ext
        for s in range(N):
            for i,j in combinations(range(len(ext)),2):
                v=tuple(det(H[s],e,ext[i],ext[j]) for e in np.eye(4,dtype=np.int64));c=gcd(*v)
                if not c:continue
                if next(x for x in v if x)<0:c=-c
                key=(s,tuple(x//c for x in v))
                if key not in ix:ix[key]=len(self.labels)+1;self.labels.append(key)
                self.t[s,i,j]=self.t[s,j,i]=ix[key];self.scale[s,i,j]=c;self.scale[s,j,i]=-c
        for i,j in combinations(range(N),2):
            if all(H[i,x]*H[j,y]==H[i,y]*H[j,x] for x,y in combinations(range(4),2)):continue
            self.labels.append((i,j));self.d[i,j]=self.d[j,i]=len(self.labels)
    def polar(self,it,plane):
        rng=np.random.default_rng(48109+137*it)
        if plane:return rng.integers(-2,3,(len(self.H),2))@rng.integers(-2,3,(2,4))
        return rng.integers(-2,3,(len(self.H),4))
    def values(self,n,plane):
        out=[]
        for it in range(n):
            a=self.polar(it,plane);out.append([a[i]@v if isinstance(v,tuple) else det(self.H[i],a[i],self.H[v],a[v]) for i,v in self.labels])
        return np.asarray(out,np.int64)
    @cache
    def factors(self,pat):
        N=len(pat);G=upper_graphs();B=defaultdict(Counter);src=Counter();S,W=source_graphs();ss=(0,1,3,4,5,6)
        for ix,(i,j) in enumerate(combinations(range(N),2)):
            if not self.d[i,j]:continue
            pp=list(pat);pp[i]-=1;pp[j]-=1;w=np.array(ordered_words(tuple(pp)),np.int16)
            for h,sg in ((i,-1),(j,-1),(N+ix,1)):
                m=np.column_stack((w,np.full(len(w),h)));ids=[];cs=[]
                for s in range(6):
                    a=(m[:,s,None],m[:,G[:,s,0]],m[:,G[:,s,1]])
                    ids.append(self.t[a]);cs.append(self.scale[a])
                r,g=np.nonzero(np.logical_and.reduce([c!=0 for c in cs]))
                box=np.sort(np.column_stack([x[r,g] for x in ids]+[np.full(len(g),self.d[i,j])]),axis=1);v=prod(x[r,g].astype(np.int64) for x in cs)*sg
                for k,l,c in zip(box,g,v):B[tuple(map(int,k))][int(l)]+=int(c)
        w=np.array(ordered_words(pat),np.int16);w=w[self.d[w[:,2],w[:,7]]!=0]
        for g,c in zip(S,W):
            if not c:continue
            ix=[];cf=np.full(len(w),c,np.int64)
            for k,s in enumerate(ss):
                q=(w[:,s],w[:,g[2*k]],w[:,g[2*k+1]]);cf*=self.scale[q];ix.append(self.t[q])
            hit=cf!=0;box=np.sort(np.column_stack(ix+[self.d[w[:,2],w[:,7]]])[hit],axis=1)
            for key,x in zip(box,cf[hit]):src[tuple(map(int,key))]+=int(x)
        keys=[];entries=[]
        for key,row in B.items():
            z=[(j,v) for j,v in row.items() if v]
            if key in src and src[key]:z.append((787,src.pop(key)))
            if z:
                j=len(keys);keys.append(key);entries.extend((i,j,v) for i,v in z)
        for key,v in src.items():
            if v:entries.append((787,len(keys),v));keys.append(key)
        return np.array(keys,np.int32).reshape(-1,7),np.array(sorted(entries),np.int64).reshape(-1,3)
def calc(keys,mat,V,p):
    A=np.zeros((len(V),788),np.int64);g,j,c=mat.T;blocks=np.unique(g,return_index=True)[1].tolist()+[len(j)]
    for i in range(0,len(V),12):
        v=V[i:i+12];z=np.ones((len(v),len(keys)),np.int64)
        for t in range(7):
            z*=v[:,keys[:,t]-1]
            if p:z%=p
        for lo,hi in zip(blocks,blocks[1:]):A[i:i+len(v),g[lo]]=z[:,j[lo:hi]]@c[lo:hi]
    return A%p if p else A
def run(n,plane,save):
    st=monotonic();h=(1,2,3,4) if '--generic' in sys.argv else (1,1,1,1);F=Family(list(np.eye(4,dtype=np.int64))+[h,tuple(2*x for x in h)]);V=F.values(n,plane);P=1009;pr=Projection(P);star=np.array([pf(x,P) for x in gz('local-data')['particular']],np.int64)
    # One representative for each occupancy orbit of S4 on the four independent axes, with one marked second harmonic.
    pats=[(2,2,1,1,1,1),(2,1,1,1,2,1),(3,1,1,1,1,1),(1,1,1,1,3,1)]
    raw=[];linear=[];record=[]
    for pat in pats:
        keys,mat=F.factors(pat);a=calc(keys,mat,V,P);assert np.array_equal(80*(a[:,:-1]@star%P)%P,a[:,-1])
        b,u=pr.project(a[:,:-1]);x=np.column_stack((b,u,a[:,-1]));raw.append(a);linear.append(x)
        c=pivots(np.vstack(linear),P)[0];s=pivots(x,P)[0];print('fixed 2h',pat,'plane',plane,'features',len(keys),'alone',len(s),430 in s,'pooled',len(c),430 in c,'seconds',round(monotonic()-st,1),flush=True)
        record.append((keys,mat))
        if 430 in c:break
    if not save:return
    name='fixed-harmonic-'+('general-' if '--generic' in sys.argv else '')+('plane' if plane else 'arbitrary')
    np.savez_compressed(hc.HERE/(name+'-1009.npz'),table=np.stack(raw).astype(np.uint16),patterns=np.array(pats[:len(raw)],np.int16))
    if 430 not in c:return
    from lagrangian_exact_detector import primes
    tables=[];allpr=[]
    for (keys,mat),check in zip(record,raw):
        b=int(abs(V).max())**7*int(abs(mat[:,2]).sum());M=1;t=np.zeros_like(check,dtype=object);used=[]
        for p in primes():
            a=calc(keys,mat,V,p);t+=M*np.asarray((a-np.asarray(t%p,np.int64))*pow(M,-1,p)%p,dtype=object);M*=p;used.append(p)
            if M>2*b:break
        t=np.where(2*t>M,t-M,t);assert int(abs(t).max())<=b and np.array_equal(np.asarray(t%P,np.int64),check);tables.append(t);allpr.append(used)
    t=np.vstack(tables);T=system(t[:,:-1],t[:,-1]);M=np.asarray(T%P,np.int64);cols=pivots(M,P)[0];rows=pivots(M[:,cols].T,P)[0];Z,R=flint_types();x=R(Z(T[rows][:,cols].tolist()).transpose()).solve(R(Z([[80*int(j==375)] for j in cols])),algorithm='dixon')
    num,de=x.numer_denom();ws=[int(num[i,0]) for i in range(len(rows))];de=int(de);l=len(t)
    assert all(sum(w*T[r,j] for r,w in zip(rows,ws))==80*de*int(j==375) for j in range(376))
    z=dict(samples=n,plane=plane,H=F.H.tolist(),patterns=pats[:len(raw)],support=[divmod(r,n) for r in rows if r<l],numerators=[str(c) for r,c in zip(rows,ws) if r<l],auxiliary_rows=[r-l for r in rows if r>=l],auxiliary_numerators=[str(c) for r,c in zip(rows,ws) if r>=l],denominator=str(de),CRT_primes=allpr,checked=376,pins={p.name:s for p,s in hc.PINS.items()})
    (hc.HERE/(name+'-exact.json')).write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print('exact 2h detector',len(z['support']),'ordinary products denominator digits',len(str(de)),'seconds',round(monotonic()-st,1),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),'--plane' in sys.argv,'--save' in sys.argv)
