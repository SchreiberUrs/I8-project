"""Lift all seven coherent 3210 tester channels to Q. Integer numerators
in the shared occupation basis are multiplied before symmetrizing flavours."""
from A0010_3210_normal import local,realmaps,trans,layer,mod,P
from A0010_3210_transpose import row,unpack,combine,controls
from A0010_flags import W
from fractions import Fraction as Q
from functools import cache,reduce
from math import factorial,lcm,gcd
from collections import Counter
import numpy as np,json
@cache
def localmap(n,kind):
    cs,_,a,b,ds=layer(n);O=cs
    D=realmaps(n,kind) if n!=1 else np.eye(len(cs),dtype=object)
    X=a.T@D@a+b.T@D@b
    assert not np.any(a.T@D@b-b.T@D@a)
    for i,j in np.ndindex(X.shape):X[i,j]=Q(X[i,j])/2**((ds[i]+ds[j])//2)
    spin=3 if n%2 else 4;k=0 if kind=='physical' else ((7 if n%2 else 8)-n)//2
    for h in range(k):
        C=layer(n+2*(h+1))[0];M=np.zeros((len(C),len(cs)),dtype=int)
        for i,seq in enumerate(cs):
            for f,a0 in enumerate(seq):
                if a0==1:
                    q=list(seq);q[f]=2;M[C.index(tuple(q)),i]+=1
        X=M@X;cs=C
    X=X*Q((-1)**k*factorial(spin-k),factorial(spin))
    den=lcm(*(v.denominator for v in X.flat));code=lambda c:sum(v<<(2*i) for i,v in enumerate(c))
    L={code(q):[(code(cs[j]),int(X[j,i]*den)) for j in range(len(cs)) if X[j,i]] for i,q in enumerate(O)}
    assert {k:[(s,mod(Q(v,den))) for s,v in z] for k,z in L.items()}==local(n,kind)
    return L,den
def clean(r,den):
    q=reduce(gcd,r.values(),den)
    return {k:v//q for k,v in r.items() if v},den//q
def apply(data,j,n,kind):
    r,d=data;L,e=localmap(n,kind)
    keys=np.fromiter(r,dtype=np.int64)
    bound=sum(abs(v) for v in r.values())*max((sum(abs(v) for _,v in xs) for xs in L.values()),default=1)
    dt=np.int64 if bound<2**62 else object
    vals=np.array(list(r.values()),dtype=dt)
    muls=sum(((keys>>(8*f+2*j))&3)<<(2*f) for f in range(4))
    pc=np.array([i.bit_count() for i in range(256)])
    arrays=[];weights=[]
    for src in np.unique(muls):
        mask=muls==src;ks=keys[mask];vs=vals[mask]
        for dst,cf in L[int(src)]:
            z=int(src)^dst
            dd=tuple((z>>(2*f))&3 for f in range(4))
            delta=sum(v<<(8*f+2*j) for f,v in enumerate(dd))
            bm,sg=trans(j,tuple(v.bit_count()%2 for v in dd))
            par=(sg+sum(pc[((ks&bm)>>(8*f))&255] for f in range(4)))&1
            arrays.append(ks^delta);weights.append(vs*(1-2*par)*cf)
    if not arrays:return {},1
    K=np.concatenate(arrays);V=np.concatenate(weights);ix=np.argsort(K);u,starts=np.unique(K[ix],return_index=True)
    vs=np.add.reduceat(V[ix],starts)
    return clean({int(k):int(v) for k,v in zip(u,vs) if v},d*e)
def packed(raw,low=False):
    r,d=raw;groups=[Counter() for _ in range(5)]
    for k,v in r.items():
        w=unpack(k)
        if low:
            assert all(x&3==1 for x in w);w=tuple(x^3 for x in w)
        b=w[0].bit_count()-2
        assert all(x.bit_count()==b+2 for x in w)
        groups[b][combine(sorted(w))]+=v
    return dict(denominator=840*d,sectors=[sorted([k,v] for k,v in g.items() if v) for g in groups])
def main():
    controls();r=row();cols={'low':packed((r[0],1),True)}
    for j,n in enumerate((5,3,1),1):cols['psi'+str(j)]=packed(apply((r[j],1),j,n,'raise'))
    bot=(r[4],1)
    for j,n in enumerate((6,4,2),1):
        cols['grav'+str(j)]=packed(apply(bot,j,n,'raise'));bot=apply(bot,j,n,'physical')
    assert not bot[0]
    original=json.loads((W/'A0010-3210-sectors.json').read_bytes())['contractions']
    for name,data in cols.items():
        if name=='low':continue
        den=data['denominator']//840
        for b,ws in enumerate(data['sectors']):
            q={k:mod(Q(v,den)) for k,v in ws if mod(Q(v,den))}
            assert q==dict(original[name][str(b)]),(name,b)
    return cols
if __name__=='__main__':print(json.dumps(main(),separators=(',',':')))

