"""Rational implicit-incidence jets isotropic for each of two complementary bivectors."""
from lagrangian_clebsch_jets import B,N7,index,inds,np,hc,calc,Projection,pivots
from itertools import product
from time import monotonic
from math import factorial,prod
import sys
P=1009
tri=[(i,j,index[tuple(x+y for x,y in zip(a,b))]) for i,a in enumerate(B[:N7]) for j,b in enumerate(B[:N7]) if sum(a)+sum(b)<=7]
I,J,C=np.array(tri,np.int64).T
def mul(a,b):
    return np.bincount(C,weights=a[I]*b[J],minlength=N7).astype(np.int64)%P
def single(it):
    rng=np.random.default_rng(17371+179*it)
    def poly(j):
        v=np.zeros(N7,np.int64)
        for i,k in enumerate(B[:N7]):
            if sum(k) and k[1-j]==k[3-j]==0:v[i]=int(rng.integers(-2,3))
        return v
    u,a,v,b=poly(0),poly(0),poly(1),poly(1)
    one=np.zeros(N7,np.int64);one[0]=1
    ab=mul(a,b);inv=one.copy()
    for _ in range(3):inv=one+mul(ab,inv)
    s=mul(u+mul(a,v),inv);t=mul(v+mul(b,u),inv)
    assert np.array_equal(s,(u+mul(a,t))%P) and np.array_equal(t,(v+mul(b,s))%P)
    # An arbitrary target-area multiplier is realized by replacing t by G(s,t).
    F=[one,s];T=[one,t]
    for d in range(2,8):F.append(mul(F[-1],s));T.append(mul(T[-1],t))
    g=t.copy()
    for degree in range(2,8):
        for j in range(1,degree+1):g+=int(rng.integers(-2,3))*mul(F[degree-j],T[j])
    return s,g%P
def implicit(it):
    rng=np.random.default_rng(731423+131*it)
    def coefficients(j):
        z=np.zeros((8,N7),np.int64)
        for k in range(8):
            for i,w in enumerate(B[:N7]):
                d=sum(w)+k
                if w[1-j]==w[3-j]==0 and 0<d<=7 and (sum(w) or k!=1):
                    z[k,i]=int(rng.integers(-2,3))
        return z
    U,V=coefficients(0),coefficients(1)
    def at(F,x):
        v=F[-1]
        for c in F[-2::-1]:v=(c+mul(x,v))%P
        return v
    s=U[0];t=V[0]
    for k in range(6):s,t=at(U,t),at(V,s)
    assert np.array_equal(at(U,t),s) and np.array_equal(at(V,s),t)
    one=np.zeros(N7,np.int64);one[0]=1
    F=[one,s];T=[one,t]
    for d in range(2,8):F.append(mul(F[-1],s));T.append(mul(T[-1],t))
    g=t.copy()
    for degree in range(2,8):
        for j in range(1,degree+1):g+=int(rng.integers(-2,3))*mul(F[degree-j],T[j])
    return s,g%P
def fg(n,offset):
    one=implicit if '--implicit' in sys.argv else single
    rows=np.asarray([one(offset+i) for i in range(n)],np.int64)
    return tuple({I:rows[:,v,index[tuple(I.count(j) for j in range(4))]]*prod(factorial(I.count(j)) for j in range(4))%P for d in range(1,8) for I in inds(d)} for v in range(2))
def check(f,g):
    from clebsch_jet_probe import cuts
    for d in range(7):
        for H in inds(d):
            for j in (0,1):
                z=sum(m*(f[tuple(sorted(X+(j,)))]*g[tuple(sorted(Y+(j+2,)))]-f[tuple(sorted(X+(j+2,)))]*g[tuple(sorted(Y+(j,)))]) for X,Y,m in cuts(H))
                assert not np.any(z%P)
def run(n,save):
    A=[];Y=[];st=monotonic();pr=Projection(P)
    for i in range(0,n,12):
        jets=fg(min(12,n-i),i)
        if i==0:check(*jets)
        a,y=calc(jets,P);A.append(a);Y.extend(y)
        if (i+12)%72==0:print('double-Poisson',i+12,round(monotonic()-st,1),flush=True)
    A=np.vstack(A);b,u=pr.project(A);cols=pivots(np.column_stack((b,u,Y)),P)[0]
    print('sample',n,'rank',len(cols),'separates source',430 in cols,'nonzero point sources',np.count_nonzero(Y),flush=True)
    if save:np.savez_compressed(hc.HERE/('double-poisson-implicit.npz' if '--implicit' in sys.argv else 'double-poisson-probe.npz'),binary=A,source=np.asarray(Y,np.uint16))
if __name__=='__main__':run(int(sys.argv[1]),'--save' in sys.argv)



