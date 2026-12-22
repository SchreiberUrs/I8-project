"""General helicity-balanced scalar prefactors in the SU8 polynomial D-term contact test."""
import three_dimensional_trace as H
from collections import Counter
from itertools import combinations
import json,numpy as np
P=H.P
permt=np.array([u for u,sg,v in H.perms])
permsgn=np.array([sg for u,sg,v in H.perms])
perme=np.array([v for u,sg,v in H.perms])
def make_data(n,seed):
    rng=np.random.default_rng(seed);out=[]
    while len(out)<n:
        A=rng.integers(0,P,(2,3));v=rng.integers(0,P,4);L=H.frame(A,v)
        if L is None:continue
        s,l,b=H.kinematics(L);xi=(rng.integers(0,P,20)@l)%P*H.sgn
        u=l@xi%P
        if 0 in u:continue
        br=np.array([L[0,i]*L[1,j]-L[0,j]*L[1,i] for i,j in H.edges])%P
        sq=br*np.array([H.sgn[i]*H.sgn[j] for i,j in H.edges])%P
        inv=np.array([pow(int(z),-1,P) for z in u]);bt=2*b*inv[:,None]*inv[None,:]%P
        # Twice the original stars. Set the complete numerator source on the right.
        target=0
        for A0 in H.tri:
            if A0[0]:continue
            B=tuple(sorted(set(range(6))-set(A0)));i,j=H.Ti[A0],H.Ti[B]
            x=[int(s[H.Ei[t]]) for t in combinations(A0,2)];y=[int(s[H.Ei[t]]) for t in combinations(B,2)]
            m=sum(x)%P
            q2=2*(H.prod(x)+H.prod(y))-m*sum(a*z for w in (x,y) for a,z in combinations(w,2))
            al,be=int(u[i]),int(u[j])
            target+=12*q2*(int(H.prod(H.sgn[list(A0)]))*al**2*be**4+int(H.prod(H.sgn[list(B)]))*al**4*be**2)
        out.append((br,sq,u,bt,-target%P))
    return tuple(np.stack(v) for v in zip(*out))
def col(spec,data):
    A,B,T=spec;br,sq,u,bt,t=data
    ids=permt[:,T].T
    ph=permsgn[:,T].prod(axis=1)
    # Oriented two-spinor brackets also acquire the sign of each reordering.
    if not hasattr(col,'edge_sign'):
        import itertools
        col.edge_sign=np.array([[1 if p[i]<p[j] else -1 for i,j in H.edges] for p in itertools.permutations(range(6))])
    ph*=col.edge_sign[:,A+B].prod(axis=1)
    fac=ph[None,:]*br[:,perme[:,A[0]]]*br[:,perme[:,A[1]]]%P
    fac=fac*sq[:,perme[:,B[0]]]%P*sq[:,perme[:,B[1]]]%P
    for ix in ids:fac=fac*u[:,ix]%P
    ht=sum(bt[:,ids[i],ids[j]] for i,j in combinations(range(8),2))
    return np.sum(fac*(ht%P),axis=1)%P
def random_col(rng):
    while True:
        A,B=[tuple(sorted(map(int,rng.integers(0,15,2)))) for _ in range(2)]
        cap=np.full(6,4)
        for i in A:cap[list(H.edges[i])]+=1
        for i in B:cap[list(H.edges[i])]-=1
        T=[]
        for n in range(8,0,-1):
            ok=[j for j,tri in enumerate(H.tri) if all(cap[k]>0 for k in tri) and all(k in tri for k in np.flatnonzero(cap==n))]
            if not ok:break
            j=int(rng.choice(ok));T.append(j);cap[list(H.tri[j])]-=1
        if len(T)==8:return A,B,tuple(sorted(T))
def reduce_u(v,aux,pivs):
    for i,b,z in pivs:
        k=int(v[i]);v=(v-k*b)%P;aux=(aux-k*z)%P
    return v,aux
def main():
    data=make_data(52,214);rng=np.random.default_rng(8971);pivs=[];chosen=[];fit=None
    for it in range(1200):
        spec=random_col(rng);v=col(spec,data);aux=np.zeros(53,dtype=np.int64);aux[len(chosen)]=1
        v,z=reduce_u(v,aux,pivs);nz=np.flatnonzero(v)
        if not len(nz):continue
        j=int(nz[0]);f=pow(int(v[j]),-1,P);pivs.append((j,v*f%P,z*f%P));chosen.append(spec)
        res,sol=reduce_u(data[-1].copy(),np.zeros(53,dtype=np.int64),pivs)
        if not np.any(res):fit=(-sol[:len(chosen)])%P;break
    more=make_data(75,413)
    good=fit is not None and np.array_equal(sum(int(c)*col(k,more) for c,k in zip(fit,chosen))%P,more[-1])
    print('mixed helicity polynomials',len(chosen),'fit',fit is not None,'75 fresh trace tests',good,flush=True)
    (H.root/'three-trace-general.json').write_text(json.dumps(dict(prime=P,selected=chosen,fit=None if fit is None else fit.tolist(),verified_mod_prime=good,examined=it+1),separators=(',',':')))
if __name__=='__main__':main()
