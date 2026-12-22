"""Sparse integer matrices in balanced limbs for exact low-order momentum jets.

SciPy supplies bounded signed int64 sparse products. Carries between limbs
are exact; no primes or coefficient reconstruction are used.
"""
from A0012_physical_kernels import *
BASE=1<<20
def nz(A):
    A=A.tocsr();A.eliminate_zeros()
    return A if A.nnz else None
def plus(A,B):return B if A is None else A if B is None else nz(A+B)
def normalized(cols):
    out=[];carry=None
    for raw in cols:
        x=plus(carry,raw)
        if x is None:out.append(None);carry=None;continue
        q=x.copy();q.data=(q.data+BASE//2)//BASE;carry=nz(q)
        if carry is not None:x=x.copy();x.data=(x.data+BASE//2)%BASE-BASE//2
        out.append(nz(x))
    while carry is not None:
        x=carry;q=x.copy();q.data=(q.data+BASE//2)//BASE;carry=nz(q)
        if carry is not None:x=x.copy();x.data=(x.data+BASE//2)%BASE-BASE//2
        out.append(nz(x))
    while out and out[-1] is None:out.pop()
    return tuple(out)
def zm(X):return normalized([X])
def zadd(A,B):
    if not A:return B
    if not B:return A
    return normalized([plus(A[i] if i<len(A) else None,B[i] if i<len(B) else None) for i in range(max(len(A),len(B)))])
def zmul(A,B):
    if not A or not B:return ()
    z=[None]*(len(A)+len(B)-1)
    for i,x in enumerate(A):
        if x is None:continue
        for j,y in enumerate(B):
            if y is not None:
                assert x.shape[1]*BASE**2*min(len(A),len(B))<2**62
                z[i+j]=plus(z[i+j],nz(x@y))
    return normalized(z)
def zpair(A,B):
    ans=0
    for i,x in enumerate(A):
        if x is None:continue
        for j,y in enumerate(B):
            if y is not None:
                assert min(x.nnz,y.nnz)*BASE**2<2**62
                ans+=int(x.multiply(y).sum())*BASE**(i+j)
    return ans
def zt(A):return tuple(x.T.tocsr() if x is not None else None for x in A)
def jets(*xs):return tuple(zm(x) for x in xs)
def poly(A,B,cap):
    out=[()]*(1+min(cap,len(A)+len(B)-2))
    for i,x in enumerate(A):
        for j,y in enumerate(B[:cap+1-i]):out[i+j]=zadd(out[i+j],zmul(x,y))
    return tuple(out)
def pT(A):return tuple(zt(a) for a in A)
def ppair(A,B,r):
    return sum(zpair(x,B[r-i]) for i,x in enumerate(A) if 0<=r-i<len(B))
def signed(A):
    A=A.copy();A.data=(A.data+P//2)%P-P//2;return A
def rawN(k):
    C,g,S,lower=free()
    slash=sum((int(x)*g[i] for i,x in enumerate(k) if x),csr_matrix((32,32),dtype=np.int64))
    return S@kron(eye(11,dtype=np.int64),slash,format='csr')@S@lower
def rawCS(C,k,p):
    rank5=exterior(exterior(C,vec(k)),vec(p));table=np.zeros(2048,dtype=np.int64)
    for m,c in rank5.items():table[m]=c
    b,a,sg,idx=cs_templates();return csr(b,a,sg*table[idx],(165,165))
def jet_chain(path,k,v,spin,init,hs,pol,ferm,static,cap):
    C=free()[0];M=init
    for i in path:
        if i==-1:
            assert not spin
            spin=True
            J=jets(mark().T@C)
        else:
            knew=add(k,hs[i])
            if i in ferm:
                a,b=(scale(-1,knew),scale(-1,v)) if spin else (k,v)
                J=jets(dC(a).T@static[i],dC(b).T@static[i])
                if not spin:J=pT(J)
                spin=not spin
            elif spin:J=jets(static[i])
            else:J=jets(rawCS(pol[i],k,hs[i]),rawCS(pol[i],v,hs[i]))
            k=knew
        M=poly(J,M,cap)
        M=poly(jets(rawN(k),rawN(v)) if spin else jets(C),M,cap)
    return k,spin,M
def means(paths,alphas,hs):
    A=B=C=0;X=(0,)*11;Y=X
    for path,weights,(x,y) in zip(paths,alphas,((1,0),(0,1),(-1,-1))):
        assert len(weights)==len(path)+1
        s=(0,)*11
        for w,id in zip(weights,(*path,None)):
            A+=w*x*x;B+=w*x*y;C+=w*y*y
            X=add(X,scale(x*w,s));Y=add(Y,scale(y*w,s))
            if id is not None and id!=-1:s=add(s,hs[id])
    U=A*C-B*B
    return U,(add(scale(-C,X),scale(B,Y)),add(scale(B,X),scale(-A,Y))),(A,B,C)
def directions(gram):
    A,B,C=gram
    # 2 adj(A) tensor eta = sum weight v v^t. All directions integral.
    for (k,l),w in [((1,0),C-B),((0,1),A-B),((1,-1),B)]:
        if not w:continue
        for i in range(5):
            for s in (-1,1):
                v=add(unit(11,i),scale(s,unit(11,5+i)))
                yield (scale(k,v),scale(l,v)),w*s
        v=unit(11,10);yield (scale(k,v),scale(l,v)),2*w

