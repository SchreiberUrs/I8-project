"""Certify that genuine tree cuts separate each affine propagator flat at generic on-shell kinematics."""
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from random import Random
import sys
import numpy as np

ROOT=Path(__file__).resolve().parent

@cache
def compositions(n):
    if n==0:
        return ((),)
    return tuple((i,)+rest for i in range(1,n+1) for rest in compositions(n-i))

def skeletons(n):
    seen=set()
    for a in range(n+1):
        for b in range(n-a+1):
            rem=n-a-b
            for i in range(rem+1):
                for j in range(rem-i+1):
                    for blocks in product(compositions(i),compositions(j),compositions(rem-i-j)):
                        key=min((a,b,tuple(sorted(blocks))),(b,a,tuple(sorted(path[::-1] for path in blocks))))
                        if key not in seen:
                            seen.add(key)
                            yield key

def rref(matrix,p):
    M=np.array(matrix,dtype=np.int64)%p
    piv=[]
    for col in range(M.shape[1]):
        i=len(piv)
        if i==len(M):
            break
        row=next((k for k in range(i,len(M)) if M[k,col]),None)
        if row is None:
            continue
        M[[i,row]]=M[[row,i]]
        v=M[i]*pow(int(M[i,col]),-1,p)%p
        M=(M-M[:,col:col+1]*v)%p
        M[i]=v
        piv.append(col)
    return M[:len(piv)],piv


class Site:
    def __init__(self,n,p):
        self.p=p
        self.n=n
        rng=Random(100*n+7)
        G=np.zeros((n-1,n-1),dtype=np.int64)
        pairs=list(combinations(range(n-1),2))
        for i,j in pairs[:-1]:
            G[i,j]=G[j,i]=rng.randrange(1,p)
        i,j=pairs[-1]
        G[i,j]=G[j,i]=(-sum(G[a,b] for a,b in pairs[:-1]))%p
        self.G=G
        pts=np.vstack((np.eye(n-1,dtype=np.int64),-np.ones(n-1,dtype=np.int64)))
        self.k=np.hstack((np.zeros((n,2),dtype=np.int64),pts))
        self.unit=np.eye(n+1,dtype=np.int64)
        assert all(self.form(k)[-1]==0 for k in self.k)

    @cache
    def quadratic(self,key):
        a,b,*coeff=key
        K=np.array(coeff,dtype=np.int64)
        return tuple(int(c)%self.p for c in (a*a,b*b,a*b,*(2*a*K),*(2*b*K),K@self.G@K))

    def form(self,k):
        return self.quadratic(tuple(map(int,k)))

    def setup(self,spec):
        a,b,blocks=spec
        left=list(range(a))
        right=list(range(a,a+b))
        label=a+b
        paths=[]
        mom=[]
        zero=np.zeros(self.n+1,dtype=np.int64)
        init=[self.unit[0],self.unit[1],-self.unit[0]-self.unit[1]-sum((self.k[i] for i in left),start=zero)]
        for path,start in zip(blocks,init):
            P=[];Q=[start]
            for n in path:
                J=list(range(label,label+n))
                label+=n
                P.append(J)
                Q.append(Q[-1]-sum(self.k[j] for j in J))
            paths.append(P);mom.append(Q)
        return left,right,paths,mom

    def cuts(self,G):
        L,R,paths,mom=G
        n=self.n
        for js in product(*(range(len(P)+1) for P in paths)):
            labs=L+[i for P,j in zip(paths,js) for J in P[:j] for i in J]
            if 2<=len(labs)<=n-2:
                rem=[i for i in range(n) if i not in labs]
                q=[m[j] for m,j in zip(mom,js)]
                yield 'three',[(labs,q),(rem,[-v for v in q])],q
        for h in range(3):
            for i,j in combinations(range(len(paths[h])+1),2):
                mid=[t for J in paths[h][i:j] for t in J]
                if len(mid)<2 or len(mid)>n-2:
                    continue
                for offs in product(*(range(len(P)+1) if k!=h else (i,) for k,P in enumerate(paths))):
                    labs=L+[t for P,k in zip(paths,offs) for J in P[:k] for t in J]
                    rem=[k for k in range(n) if k not in labs and k not in mid]
                    if not labs or not rem:
                        continue
                    q=[m[k] for m,k in zip(mom,offs)]
                    r=[-v for v in q]
                    r[h]=-mom[h][j]
                    yield 'four',[(mid,[-mom[h][i],mom[h][j]]),(labs,q),(rem,r)],q+[mom[h][j]]

    def other_forms(self,parts):
        extra=set()
        for labels,cut in parts:
            v=[self.k[i] for i in labels]+cut
            assert not any(sum(v))
            for size in range(2,len(v)-1):
                for inds in combinations(range(1,len(v)),size):
                    x=self.form(sum(v[i] for i in inds))
                    if any(x[:-1]):
                        extra.add(x)
                    elif x[-1]==0:
                        return None
        return extra

    def check(self,spec):
        a,b,paths=spec
        if max((a,b)+tuple(v for P in paths for v in P))>=self.n-1:
            return 'terminal',None
        G=self.setup(spec)
        full=Counter(self.form(q) for P in G[-1] for q in P)
        forms=list(full)
        M,piv=rref(forms,self.p)
        if len(forms[0])-1 in piv:
            return 'empty_flat',None
        if len(piv)!=len(forms):
            return 'dependent_flat',spec
        bad=[]
        for kind,parts,cut in self.cuts(G):
            if any(full[self.form(q)]!=1 for q in cut):
                continue
            extra=self.other_forms(parts)
            if extra is None:
                continue
            ext=list(extra-set(full))
            if not ext:
                return kind,None
            Q=np.array(ext,dtype=np.int64)
            residue=(Q-Q[:,piv]@M)%self.p
            if np.all(np.any(residue,axis=1)):
                return kind,None
            if not bad:
                bad=[len(ext),sum(~np.any(residue,axis=1)),parts[0][0]]
        return 'overlap',(spec,list(map(str,bad)))

def main():
    n=int(sys.argv[1]) if len(sys.argv)>1 else 5
    p=int(sys.argv[2]) if len(sys.argv)>2 and sys.argv[2].isdigit() else 65537
    w=Site(n,p)
    counts=Counter();fail=[]
    for i,spec in enumerate(skeletons(n)):
        if i%100==0 and (ROOT/'STOP').exists():
            raise SystemExit('STOP')
        status,err=w.check(spec)
        counts[status]+=1
        if err:
            fail.append(err)
    print(n,counts,'fails',fail[:10],flush=True)
    if '--save' in sys.argv:
        out=dict(n=n,prime=p,gram=w.G.tolist(),counts=dict(counts),failures=fail,
                 script_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
        (ROOT/f'proper-coverage-{n}-{p}.json').write_text(json.dumps(out,indent=2)+'\n')

if __name__=='__main__':
    main()

