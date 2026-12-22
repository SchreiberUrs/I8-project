"""Integral Hamiltonian-generated Clebsch rows, bounded CRT tensor evaluation, and rational normalization."""
from lagrangian_clebsch_jets import B,BH,N7,index,operator
from clebsch_jet_probe import np,hc,inds,cuts,pairs,dual,sgn,Jets,dense,upper_graphs,source_graphs,plan_function
from clebsch_fourier_exact import system,flint_types
from clebsch_upper_projection import pivots
from math import factorial,prod,comb,isqrt
from functools import cache
from hashlib import sha256
from fractions import Fraction as Q
from time import monotonic
import json,sys
COMMON=factorial(12)
@cache
def fac(w):return prod(factorial(x) for x in w)
def scalars(n,first):
    I,K,C,W=operator();out=[{} for _ in range(2)]
    for it in range(n):
        rng=np.random.default_rng(23867+193*(first+it));h=np.zeros(len(B),np.int64)
        h[BH]=rng.integers(-2,3,len(BH));coef=(h[I]*W).astype(object)
        for ax,dct in enumerate(out):
            v=np.zeros(N7,dtype=object);e=[0]*4;e[ax]=1;v[index[tuple(e)]]=1
            terms=[v]
            for r in range(1,7):
                u=np.zeros(N7,dtype=object);np.add.at(u,C,coef*v[K]);v=u;terms.append(v)
            for d in range(1,8):
                for A in inds(d):
                    w=tuple(A.count(j) for j in range(4));key=index[w]
                    if not it:dct[A]=np.zeros(n,dtype=object)
                    dct[A][it]=fac(w)*sum(terms[r][key]*(factorial(d-1)//factorial(r)) for r in range(d))
    return out
def tensors(f,g):
    N=len(f[(0,)]);out=[]
    for d in range(7):
        z=np.zeros((N,len(inds(d)),6),dtype=object)
        for k,A in enumerate(inds(d)):
            for x,y,m in cuts(A):
                c=m*comb(d,len(x))
                xx=[tuple(sorted(x+(j,))) for j in range(4)];yy=[tuple(sorted(y+(j,))) for j in range(4)]
                for l,(a,b) in enumerate(pairs):
                    z[:,k,dual[l]]+=int(sgn[l])*c*(f[xx[a]]*g[yy[b]]-f[xx[b]]*g[yy[a]])
        out.append(z)
    return out
def modulus(J,p):
    c=object.__new__(Jets);c.n=len(J[0]);c.prime=p;c.tensor={};c.end={};c.components=[{} for _ in range(6)]
    raw=[np.array(z%p,np.int64)*pow(factorial(d),-1,p)%p for d,z in enumerate(J)]
    for d,z in enumerate(raw):
        if d<=5:
            t=np.zeros((c.n,4,4)+(4,)*d)
            for j,(a,b) in enumerate(pairs):v=dense(z[:,:,j],d);t[:,a,b]=v;t[:,b,a]=(-v)%p
            c.tensor[d]=t
        if d>=2:
            c.end[d]=dense(-np.einsum('nsi,ni->ns',z,raw[0][:,0,dual]*sgn)%p,d).astype(float)
            for j in range(6):c.components[j][d]=dense(z[:,:,j],d).astype(float)
    return c
def calc(J,p):
    c=modulus(J,p);G=upper_graphs().reshape(-1,12);A=np.array([c.value(g,c.end) for g in G]).T
    S,weights=source_graphs();left=np.array([c.value(S[0][:4],q) for q in c.components]).T;y=np.zeros(c.n,np.int64)
    for w,g in zip(weights,S):
        if not w:continue
        r=np.array([c.value([i-3 for i in g[4:]],q) for q in c.components]).T
        y=(y+(w%p)*((left*r[:,dual]*sgn).sum(axis=1)%p))%p
    return (COMMON%p)*np.column_stack((A,y))%p
def bound(jets):
    M=[max(int(abs(J[d]).max()) for J in jets) for d in range(7)]
    def control(g,endpoint):
        ds,r,*_=plan_function()(tuple(g))
        deg=list(ds)+[r]+([0] if endpoint else [])
        return Q(4**(2*len(ds))*(6 if endpoint else 1)*prod(M[d] for d in deg),prod(factorial(d) for d in deg))
    top=max(control(g,True) for g in upper_graphs().reshape(-1,12))
    S,w=source_graphs();src=6*control(S[0][:4],False)*sum(abs(v)*control([i-3 for i in g[4:]],False) for v,g in zip(w,S))
    return int(COMMON*max(top,src))+1
def primes():
    p=499979
    while True:
        if all(p%j for j in range(2,isqrt(p)+1)):yield p
        p-=2
def run(n,save):
    st=monotonic();J=[tensors(*scalars(min(12,n-i),i)) for i in range(0,n,12)];bd=bound(J);print('exact tensor bound bits',bd.bit_length(),'setup',round(monotonic()-st,1),flush=True)
    m=1;A=np.zeros((n,788),dtype=object);used=[]
    for p in primes():
        z=np.vstack([calc(t,p) for t in J]);assert 6*p*p<2**63
        A+=m*np.array((z-np.asarray(A%p,np.int64))*pow(m,-1,p)%p,dtype=object)
        m*=p;used.append(p);print('CRT',len(used),m.bit_length(),'bits',round(monotonic()-st,1),flush=True)
        if m>2*bd:break
    A=np.where(2*A>m,A-m,A);assert int(abs(A).max())<=bd
    ref=np.load(hc.HERE/'lagrangian-clebsch-jets-1009.npz');assert np.array_equal(np.asarray(A[:,:-1]%1009,np.int64),ref['binary'][:n]*int(COMMON%1009)%1009)
    assert np.array_equal(np.asarray(A[:,-1]%1009,np.int64),ref['source'][:n].astype(np.int64)*int(80*COMMON%1009)%1009)
    T=system(A[:,:-1],A[:,-1]);red=np.asarray(T%1009,np.int64);cols=pivots(red,1009)[0];assert cols[-1]==375
    rows=pivots(red[:,cols].T,1009)[0];Z,R=flint_types();V=R(Z(T[rows][:,cols].tolist()).transpose()).solve(R(Z([[int(j==375)*80] for j in cols])),algorithm='dixon')
    num,den=V.numer_denom();nums=[int(num[i,0]) for i in range(len(rows))];den=int(den)
    assert all(sum(w*T[r,j] for r,w in zip(rows,nums))==80*den*int(j==375) for j in range(376))
    rec=dict(kind='exp(ad_H) applied to the two commuting coordinates q0,q1, up to degree 7; H starts at degree 3',
       jets=n,seed_rule='23867+193*index; rng.integers(-2,3) in the degree-lexicographic Hamiltonian order of lagrangian_clebsch_jets.py',
       support=[j for j in rows if j<n],numerators=[str(w*COMMON) for j,w in zip(rows,nums) if j<n],
       auxiliary_rows=[j-n for j in rows if j>=n],auxiliary_numerators=[str(w) for j,w in zip(rows,nums) if j>=n],
       denominator=str(den),common_integer_row_scaling=COMMON,CRT_primes=used,integer_bound=str(bd),
       checked_all_columns=376,public_inputs={p.name:s for p,s in hc.PINS.items()})
    if save:(hc.HERE/'lagrangian-clebsch-exact.json').write_text(json.dumps(rec,indent=2)+'\n',encoding='utf-8')
    print('rational normalizing rule',len(rec['support']),'jets, denominator digits',len(str(den)),'runtime',round(monotonic()-st,1),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),'--save' in sys.argv)

