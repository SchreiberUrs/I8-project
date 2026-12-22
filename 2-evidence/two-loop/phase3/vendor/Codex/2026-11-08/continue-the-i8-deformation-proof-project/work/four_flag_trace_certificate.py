"""A 13-square modular minor separates the mixed source from the entire 12-dimensional SU8 contact space."""
import json
import numpy as np
from itertools import combinations
from math import prod
import three_trace_general as G
import three_dimensional_trace as H
def make(f,p):
    a=np.array(f['A']);L=H.frame(a,f['v'],p)
    if L is None:return
    ss,l,b=H.kinematics(L,p)
    xi=np.array(f['xi_weights'])@l%p*H.sgn;u=l@xi%p
    if 0 in u:return
    assert not np.any(L@xi%p)
    br=np.array([L[0,i]*L[1,j]-L[0,j]*L[1,i] for i,j in H.edges])%p
    sq=br*np.array([H.sgn[i]*H.sgn[j] for i,j in H.edges])%p
    inv=np.array([pow(int(x),-1,p) for x in u]);bt=2*b*inv[:,None]*inv[None,:]%p
    target=0
    for A in H.tri:
        if A[0]:continue
        B=tuple(sorted(set(range(6))-set(A)));ia,ib=H.Ti[A],H.Ti[B]
        x=[int(ss[H.Ei[w]]) for w in combinations(A,2)];y=[int(ss[H.Ei[w]]) for w in combinations(B,2)]
        m=sum(x)%p
        if not m:return
        assert m==sum(y)%p
        q2=2*(prod(x)+prod(y))-m*sum(v*w for ls in (x,y) for v,w in combinations(ls,2))
        al,be=int(u[ia]),int(u[ib])
        target+=12*q2*(int(prod(H.sgn[list(A)]))*al**2*be**4+int(prod(H.sgn[list(B)]))*al**4*be**2)
    return br,sq,u,bt,-target%p
def matrix(specs,fixtures,p):
    G.P=p
    data=[make(f,p) for f in fixtures]
    if any(v is None for v in data):return
    d=tuple(np.stack(v) for v in zip(*data))
    return np.column_stack([G.col(s,d) for s in specs]+[d[-1]])
def det(z,p):
    a=z.copy()%p;d=1
    for i in range(len(a)):
        v=np.flatnonzero(a[i:,i])
        if not len(v):return 0
        k=i+int(v[0])
        if k!=i:a[[i,k]]=a[[k,i]];d=-d
        g=int(a[i,i]);d=d*g%p
        a[i+1:,i:]=(a[i+1:,i:]-(a[i+1:,i]*pow(g,-1,p)%p)[:,None]*a[i,i:])%p
    return d%p
def main():
    specs=json.loads((H.root/'three-trace-general.json').read_text())['selected']
    assert len(specs)==12
    for A,B,T in specs:
        for i in range(6):
            assert sum(i in H.tri[t] for t in T)-sum(i in H.edges[x] for x in A)+sum(i in H.edges[x] for x in B)==4
    rng=np.random.default_rng(824);fs=[]
    for attempt in range(20):
        while len(fs)<13:
            f=dict(A=rng.integers(-5,6,(2,3)).tolist(),v=rng.integers(-5,6,4).tolist(),xi_weights=rng.integers(-4,5,20).tolist())
            if all(make(f,p) is not None for p in (1009,1013)):fs.append(f)
        mats=[matrix(specs,fs,p) for p in (1009,1013)]
        ds=[det(a,p) for a,p in zip(mats,(1009,1013))]
        if all(ds):break
        fs=[]
    assert all(ds),ds
    assert json.loads((H.root/'four-flag-dimension.json').read_text())['dimension']==12
    print('full 12-dimensional contact image; 13x13 determinants',ds,flush=True)
    (H.root/'four-flag-trace-certificate.json').write_text(json.dumps(dict(specs=specs,fixtures=fs,primes=[1009,1013],minors=ds,matrices=[z.tolist() for z in mats]),indent=1))
if __name__=='__main__':main()
