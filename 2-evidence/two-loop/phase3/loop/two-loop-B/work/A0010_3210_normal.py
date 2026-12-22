"""Convert the 3210 ordinary row to fixed-five-plane coherent test states.
Fermion coefficient targets use true spin 3/2. At the top splice split off
the earliest missing graviton and use a true spin-2 completion. Sparse
contraction in this file is over F_p for a characteristic-zero rank LOWER
bound only. The underlying one-leg maps are separately rational.
"""
from A0010_3210_transpose import row,unpack,combine,controls,np,Counter,json
from A0010_fock_project import layer
from A0010_3210_primitive import masks,geometry,star,wedge,array_rows
from A0010_fiveplane import matrices
from A0010_trace import side
from fractions import Fraction as F
from itertools import product
from math import factorial
from functools import cache
from flint import fmpq_mat
P=65537
def mod(a):
    a=F(int(a.numerator),int(a.denominator));return (a.numerator%P)*pow(a.denominator%P,-1,P)%P
def modmat(A):return np.array([mod(x) for x in A.flat],dtype=np.int64).reshape(A.shape)
def realmaps(n,kind):
    cols=masks(n);N=len(cols);I=np.eye(N,dtype=object);om,phi=geometry()
    if n in (3,5):
        ms,_,K=matrices();ids=[ms.index(m if n==3 else 255^m) for m in cols]
        sg=np.array([1 if n==3 else side(255^m,m) for m in cols],dtype=object)
        return (11*I-K[np.ix_(ids,ids)]*sg[:,None]*sg[None,:])*F(21,18)
    ps=om if n==2 else list(map(star,om)) if n==6 else [wedge(a,b) for j,a in enumerate(om) for b in om[j:]]
    a=fmpq_mat(array_rows(ps,cols));g=a.transpose()*(a*a.transpose()).inv()*a
    G=np.array([[F(int(g[i,j].p),int(g[i,j].q)) for j in range(N)] for i in range(N)],dtype=object)
    if kind=='physical':return I-G
    if n in (2,6):return 7*G
    q=np.array([phi.get(m,0) for m in cols],dtype=object);sing=np.outer(q,q)*F(1,14)
    v=ps[0];angle=sum(c*phi.get(m,0) for m,c in v.items())
    assert F(angle**2,sum(c*c for c in v.values())*14)==F(3,7)
    return sing*F(7,3)+(G-sing)*F(189,4)
@cache
def local(n,kind):
    cs,cols,a,b,ds=layer(n);dim=len(cs);D=realmaps(n,kind) if n!=1 else np.eye(dim,dtype=object)
    assert cols==masks(n)
    R=modmat(D);re=(a.T@R@a+b.T@R@b)%P;im=(a.T@R@b-b.T@R@a)%P
    assert not np.any(im),'maps real in unit Fock basis'
    den=(np.array(ds)[:,None]+np.array(ds)[None,:])//2
    re=re*np.array([pow(2,-int(v),P) for v in den.flat],dtype=np.int64).reshape(den.shape)%P
    orig=cs;spin=3 if n%2 else 4;target=7 if n%2 else 8
    k=0 if kind=='physical' else (target-n)//2
    for m in range(k):
        c2=layer(n+2*(m+1))[0];U=np.zeros((len(c2),len(cs)),dtype=np.int64)
        for j,seq in enumerate(cs):
            for i,v in enumerate(seq):
                if v==1:
                    z=list(seq);z[i]=2;U[c2.index(tuple(z)),j]+=1
        re=U@re%P;cs=c2
    coeff=mod(F((-1)**k*factorial(spin-k),factorial(spin)))
    re=re*coeff%P
    def code(c):return sum(x<<(2*i) for i,x in enumerate(c))
    return {code(q):[(code(cs[j]),int(re[j,i])) for j in range(len(cs)) if re[j,i]] for i,q in enumerate(orig)}
@cache
def trans(j,dx):
    # Pull out the local raw leg, then restore species-major order. The
    # change in ordering depends only on the parity difference per flavour.
    f=[i for i,x in enumerate(dx) if x]
    mask=0;sign=0
    for i in f:
        sign+=3*(3-i)
        for s in range(4):
            for g in range(4):
                if (s<j and g>i) or (s>j and g<i):mask^=3<<(8*g+2*s)
    return mask,sign&1
def apply(r,j,n,kind,collapse=False):
    L=local(n,kind);look={}
    for src,zs in L.items():
        ls=[(src>>(2*f))&3 for f in range(4)];actions=[]
        for dst,cf in zs:
            ds=[(dst>>(2*f))&3 for f in range(4)];diff=[(l^d).bit_count()%2 for l,d in zip(ls,ds)]
            mask,sg=trans(j,tuple(diff))
            delta=sum((a^b)<<(8*f+2*j) for f,(a,b) in enumerate(zip(ls,ds)))
            actions.append((delta,mask,sg,cf))
        look[src]=actions
    w=Counter()
    # Vectorize grouping by source one-leg state; native bit counts are used
    # for signs, then repeated packed basis monomials coalesce in one sort.
    keys=np.fromiter(r.keys(),dtype=np.int64);vs=np.fromiter((v%P for v in r.values()),dtype=np.int64)
    src=sum(((keys>>(8*f+2*j))&3)<<(2*f) for f in range(4))
    pc=np.array([i.bit_count() for i in range(256)],dtype=np.int64)
    arrays=[];vals=[]
    for q in np.unique(src):
        test=src==q;ks=keys[test];v=vs[test]
        for delta,mask,sg,cf in look[int(q)]:
            ns=ks^delta;ms=ks&mask
            sign=1-2*((sg+sum(pc[(ms>>(8*f))&255] for f in range(4)))&1)
            if collapse:
                aa=np.stack([(ns>>(8*f))&255 for f in range(4)]);ok=np.all(pc[aa]==4,axis=0)
                aa.sort(axis=0);ns=sum(aa[f]<<(8*f) for f in range(4))
                arrays.append(ns[ok]);vals.append((v*sign*cf%P)[ok])
            else:arrays.append(ns);vals.append(v*sign*cf%P)
    if not arrays:return {}
    k=np.concatenate(arrays);v=np.concatenate(vals);ix=np.argsort(k);k=k[ix];v=v[ix]
    un,idx=np.unique(k,return_index=True);out=np.add.reduceat(v,idx)%P
    return {int(a):int(b) for a,b in zip(un,out) if b}
def series():
    rr=row();cols={}
    for j,n in enumerate((5,3,1),1):cols['psi'+str(j)]=apply(rr[j],j,n,'raise',True)
    bottom=rr[4]
    for j,n in enumerate((6,4,2),1):
        cols['grav'+str(j)]=apply(bottom,j,n,'raise',True)
        bottom=apply(bottom,j,n,'physical')
    assert not bottom,'entire projected norm vanishes on actual 21x42x21'
    return cols
def main():
    controls();cols=series()
    return dict(prime=P,denominator=840,raw_sector=2,contractions={n:[[k,v] for k,v in sorted(z.items())] for n,z in cols.items()},
                support={n:len(z) for n,z in cols.items()})
if __name__=='__main__':print(json.dumps(main(),separators=(',',':')))
