"""Sparse integer CJS CS/Pauli and rigid T(C,psi) kernels in the same Witt frame.

For timing we strip the common action units and use 81 times the simple
Rarita numerator and four times the rigid variation. No longitudinal component
of a propagator is discarded. One prime is used only to certify nonzero
polynomial contractions and benchmark the numerator path.
"""
import sys
from pathlib import Path
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import lcm,gcd,prod
from time import perf_counter
import json
import numpy as np
from A0012_top_waves import (G,TRACK,R,add,scale,dot,sparse,form,odd,rs_gauge,slot_n,hdata,
                              neg_matrix,basis,PAIRS,unit,vp)
from A0012_nine_plane import qmatrix
if not __import__('importlib').util.find_spec('scipy'):
    sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'vendor/Codex/I8-allorder/work/dtype-sparse-lib'))
from scipy.sparse import csr_matrix,coo_matrix,eye,kron

P=65537;DIM=11
C3=list(combinations(range(11),3));C4=list(combinations(range(11),4))
def mask(I):return sum(1<<v for v in I)
M3=list(map(mask,C3));M4=list(map(mask,C4))
IX3={v:i for i,v in enumerate(M3)};IX4={v:i for i,v in enumerate(M4)}
FULL=2047
def weightsign(a,b):
    return -1 if sum((b% (1<<i)).bit_count() for i in range(11) if a&(1<<i))%2 else 1
def csr(i,j,v,shape):return coo_matrix((np.array(v,dtype=np.int64),(np.array(i,dtype=np.int32),np.array(j,dtype=np.int32))),shape=shape).tocsr()
def mod(A,p=P):
    A=A.tocsr();A.data%=p;A.eliminate_zeros()
    return A
def bound(A):return int(abs(A.data).max()) if A.nnz else 0
def mm(A,B,p=P):
    assert A.shape[1]*bound(A)*bound(B)<2**62
    return mod(A@B,p)
@cache
def Bblade(m):
    X=np.zeros((32,32),dtype=np.int64)
    for j in range(32):
        for k,c in G['blade_basis'](m,j).items():
            i=31^k;X[i,j]=c*int(G['bil']({i:1},{k:1}))
    i,j=np.nonzero(X);return i,j,X[i,j]
@cache
def pauli_templates():
    # D rows label F's 330 components; columns label two ordered gravitini.
    I=[];J=[];V=[]
    for fi,f in enumerate(M4):
        for a in range(11):
            d=G['dual'](a)
            for b in range(11):
                e=G['dual'](b)
                if a==b:continue
                terms=[]
                if not f&(1<<a) and not f&(1<<b):
                    s=weightsign(1<<a,f)*weightsign(f|(1<<a),1<<b)
                    terms.append((f|(1<<a)|(1<<b),s))
                if f&(1<<d) and f&(1<<e):
                    t=f^(1<<d)
                    s=(-1)**((f% (1<<d)).bit_count()+(t% (1<<e)).bit_count())
                    terms.append((t^(1<<e),s))
                for m,s in terms:
                    i,j,w=Bblade(m);I.extend([fi]*len(w));J.extend(((32*a+i)*352+32*b+j).tolist());V.extend((s*w).tolist())
    D=csr(I,J,V,(330,352*352));D.eliminate_zeros()
    T=D.tocoo();assert np.max(abs(D.data))<128
    assert (D+D[:,np.arange(352*352).reshape(352,352).T.ravel()]).nnz==0
    return D,T.row,T.col//352,T.col%352,T.data
@cache
def cs_templates():
    i=[];j=[];v=[];key=[]
    for a,A in enumerate(M3):
        for b,B in enumerate(M3):
            if A&B:continue
            m=FULL^(A|B)
            i.append(b);j.append(a);v.append(weightsign(A,B)*weightsign(A|B,m));key.append(m)
    return tuple(np.array(x,dtype=np.int64) for x in (i,j,v,key))
@cache
def cs_vertex_templates():
    # Sparse trilinear left endpoint: for each pair of disjoint 3-forms the third
    # comes from a 5-index remainder, leaving the two derivative indices.
    count=0;ii=[];jj=[];kk=[];ds=[];sg=[]
    for i,A in enumerate(M3):
        for j,B in enumerate(M3):
            if A&B:continue
            rest=tuple(t for t in range(11) if not ((A|B)>>t)&1)
            for C in combinations(rest,3):
                c=mask(C);rem=FULL^(A|B|c)
                ii.append(i);jj.append(j);kk.append(IX3[c]);ds.append(rem)
                sg.append(weightsign(A,B)*weightsign(A|B,c)*weightsign(A|B|c,rem))
    return tuple(np.asarray(x,dtype=np.int64) for x in (ii,jj,kk,ds,sg))
def exterior(a,b):
    d={}
    for i,c in a.items():
        for j,v in b.items():
            if not i&j:d[i|j]=d.get(i|j,0)+weightsign(i,j)*c*v
    return {k:v for k,v in d.items() if v}
def vec(v):return {1<<i:c for i,c in enumerate(v) if c}
def CS(C,k,p):
    rank5=exterior(exterior(C,vec(k)),vec(p));table=np.zeros(2048,dtype=np.int64)
    for m,c in rank5.items():table[m]=c%P
    b,a,sg,idx=cs_templates();return mod(csr(b,a,sg*table[idx],(165,165)))
def pauli(F):
    D=pauli_templates()[0];row=csr([0]*len(F),[IX4[m] for m in F],list(F.values()),(1,330))
    return mod(mm(row,D).reshape((352,352)).T)
def dC(k):
    a=[];b=[];v=[]
    for j,m in enumerate(M3):
        for i,c in enumerate(k):
            if c and not m&(1<<i):
                a.append(IX4[m|(1<<i)]);b.append(j);v.append(c*weightsign(1<<i,m))
    return csr(a,b,v,(330,165))
def pauli_mixed(psi):
    D,fi,a,b,w=pauli_templates()
    h=np.zeros(352,dtype=np.int64)
    for (i,m),v in psi.items():h[32*i+m]=v%P
    return mod(csr(fi,b,h[a]*w,(330,352)))
@cache
def free():
    cm=np.zeros((165,165),dtype=np.int64)
    for j,x in enumerate(C3):
        ids=tuple(G['dual'](a) for a in x);sg=(-1)**sum(i>j for z,i in enumerate(ids) for j in ids[z+1:])
        cm[IX3[mask(ids)],j]=sg
    C=csr_matrix(cm);B=csr_matrix([[G['bil']({i:1},{j:1}) for j in range(32)] for i in range(32)],dtype=np.int64)
    E=csr_matrix([[int(G['dual'](i)==j) for j in range(11)] for i in range(11)],dtype=np.int64)
    gamma=[csr_matrix([[int(G['gamma'](i,{b:1}).get(a,0)) for b in range(32)] for a in range(32)]) for i in range(11)]
    from scipy.sparse import bmat
    I=eye(352,format='csr',dtype=np.int64)
    S=9*I-bmat([[gamma[G['dual'](i)]@gamma[j] for j in range(11)] for i in range(11)],format='csr')
    lower=kron(E,B.T,format='csr')
    # Field redefinition H=1-Gamma Gamma/2; N=(1-Gamma Gamma/9) slash (1-Gamma Gamma/9).
    assert (C@C-eye(165,format='csr')).nnz==0
    return C,gamma,S,lower
def N(k):
    C,g,S,lower=free()
    slash=sum((int(x)*g[i] for i,x in enumerate(k) if x),csr_matrix((32,32),dtype=np.int64))
    return mod(S@kron(eye(11,dtype=np.int64),slash,format='csr')@S@lower)
@cache
def mark():
    rows=[];cols=[];values=[]
    for i,(a,b,c) in enumerate(C3):
        for x,y,z,sg in ((a,b,c,1),(a,c,b,-1),(b,c,a,1)):
            u,v=G['dual'](x),G['dual'](y);orient=1 if u<v else -1
            key=(1<<u)|(1<<v)
            for m in range(32):
                val=-sg*orient*G['bil']({0:1},G['blade_basis'](key,m))
                if val:rows.append(i);cols.append(32*z+m);values.append(val)
    return csr(rows,cols,values,(165,352))
def to_int(state):
    vals={k:Q(v) for k,v in state.items()};den=lcm(*(z.denominator for z in vals.values()))
    nums={k:int(v*den) for k,v in vals.items()};g=gcd(*nums.values()) or 1
    return {k:v//g for k,v in nums.items()},Q(g,den)
@cache
def inputs(row=0,orientation=0,axis=0):
    fs,ww=vp.load_public()
    if not ww[row]:raise ArithmeticError('inactive D9 row')
    h,vel,cuts=hdata();hard=basis(neg_matrix(h,(0,2)),(0,2),15)['positive']
    pol={};factors=[]
    for i in range(10):
        if i<8:
            a=tuple(fs[row][2][i])+(0,);s=form(h[i],a)
            for j,k in hard:
                if i==j:s=G['charge'](sparse(h[i]),{1<<k if k<5 else mask(PAIRS[k-5]):1},s)
        elif i==8+orientation:
            x=add(unit(5,axis),scale(-Q(h[i][axis],h[i][4]),unit(5,4)))
            s=odd(h[i],x)
        else:s=form(h[i],unit(5,axis))
        raw=rs_gauge(h[i],slot_n(h[i],h[i],h[i]),s[1]) if s[0] else s[1][1]
        pol[i],f=to_int(raw);factors.append(f)
    return [tuple(t)+(0,)*6 for t in h],pol,[0,2,8+orientation],prod(factors)
def split_word(paths,loop,row=0,orientation=0,axis=0,close=True):
    hs,pol,ferm,fac=inputs(row,orientation,axis)
    C=free()[0];PT=mm(mark().T,C)
    loops=list(loop)+[scale(-1,add(*loop))]
    e=[];mat=[];stats=CounterLocal();neg=lambda k:scale(-1,k)
    for j,path in enumerate(paths):
        k=loops[j];spin=False;M=C
        for i in path:
            if i==-1:
                assert not spin and j==0
                H=PT;spin=True;knew=k;family='T'
            elif i in ferm:
                kC=neg(add(k,hs[i])) if spin else k
                H=mm(dC(kC).T,pauli_mixed(pol[i]))
                if not spin:H=H.T
                spin=not spin;knew=add(k,hs[i]);family='Pauli mixed'
            else:
                knew=add(k,hs[i])
                H=pauli(exterior(vec(hs[i]),pol[i])) if spin else CS(pol[i],k,hs[i])
                family='Pauli spin' if spin else 'CS form'
            st=perf_counter();M=mm(N(knew) if spin else C,mm(H,M));k=knew
            stats.add(family,perf_counter()-st,M.nnz)
        assert spin==(j!=1)
        e.append(k);mat.append(M)
    assert add(*e)==(0,)*11
    if not close:return None,stats.data
    st=perf_counter()
    i,j,k,ds,sg=cs_vertex_templates();left=exterior(vec(loops[0]),vec(loops[1]))
    vals=np.zeros(2048,dtype=np.int64)
    for m,x in left.items():vals[m]=x%P
    L=mod(csr(j,i*165+k,vals[ds]*sg,(165,165*165)))
    # Contract the right Pauli endpoint on each open path-1 form at once.
    # R_C(b) is the spinor bilinear; L and the form path give its dual CS slice.
    B=mm(mat[1],L);F=dC(e[1]).tocsc();R=pauli_templates()[0]
    total=0;used=0
    for b in range(165):
        left=B.getrow(b)
        if not left.nnz:continue
        sl=mm(F.getcol(b).T,R).reshape((352,352)).tocsr()
        if not sl.nnz:continue
        V=mm(mat[0].T,mm(sl,mat[2]))
        total=(total+int(V.multiply(left.reshape((165,165))).sum()))%P;used+=1
    stats.add('two endpoint contraction',perf_counter()-st,used)
    return int(total),stats.data
class CounterLocal:
    def __init__(self):self.data={}
    def add(self,k,t,n):
        row=self.data.setdefault(k,[0,0.,0]);row[0]+=1;row[1]+=t;row[2]+=n
if __name__=='__main__':
    from random import Random
    rng=Random(11701);k,l=[tuple(rng.randrange(-2,3) for _ in range(11)) for _ in range(2)]
    # Each external field is used once. The marked split is C -> psi;
    # the final spinor on path 2 requires an odd number of external spinors.
    paths=((1,3,-1,4),(0,2,5,6),(7,8,9))
    t=perf_counter();v,stats=split_word(paths,(k,l));print(json.dumps(dict(value_mod65537=v,paths=paths,
       priming_and_evaluation_seconds=perf_counter()-t,k=k,l=l,stats=stats),indent=2))

