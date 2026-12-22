"""Thirteen-denominator split: HFF at the left and a varied Pauli tensor at the right.
One three-form resides at the right H-psi-psi-F vertex. The short bare
C<-psi path carries T; the second bare path is a de Donder graviton.
A single remaining Wick pairing is either on the short loop or the long one.
"""
from A0012_quartic_endpoint import *
from scipy.sparse import vstack
def pmat(f):
    if not f:return csr_matrix((352,352),dtype=np.int64)
    M=pauli_templates()[0];rr=csr([0]*len(f),[IX4[m] for m in f],list(f.values()),(1,330))
    return (rr@M).reshape((352,352)).tocsr()
@cache
def structural(label,cnf):
    hs,pol,ferm,_=inputs(*cnf);F=exterior(vec(hs[label]),pol[label]);D=pmat(F);fc=Fc(hs[label],pol[label])
    pts=[];eye4=eye(330,dtype=np.int64,format='csr');eyeS=eye(32,dtype=np.int64,format='csr')
    for a,b in combinations_with_replacement(range(11),2):
        U=csr([a,b],[dual(b),dual(a)],[1,1],(11,11))
        V=kron(U,eyeS,format='csr');tr=2*int(a==dual(b))
        Fy=(hact(a,b)@fc).tocoo();f={M4[i]:int(v) for i,v in zip(Fy.row,Fy.data) if v}
        H=tr*D-V.T@D-D@V-pmat(f);H.eliminate_zeros()
        if not H.nnz:continue
        assert not (H+H.T).nnz
        S=c4metric()@(9*hact(dual(a),dual(b))-6*int(a==dual(b))*eye4)
        pts.append((S,[(openT(k)@H)*(1 if a==b else 2) for k in range(11)]))
    # Weyl scaling check: the gamma tangent vectors and F test contribute
    # 2+4 inverse frames; the volume contributes eleven / two in d_H.
    # For H=eta, twice the ordinary derivative is (11-6)D.
    return pts
@cache
def dunit(i):return dC(unit(11,i))
@cache
def Y(label,cnf,i,k):
    # k indexes the slash numerator on the adjacent bare spinor.
    Z=csr_matrix((330,352),dtype=np.int64);d=dunit(i)
    for S,M in structural(label,cnf):Z+=S@d@M[k]
    Z.eliminate_zeros();return Z
@cache
def e1(label,cnf,j):
    a=sum((Y(label,cnf,i,dual(i)) for i in range(11)),csr_matrix((330,352),dtype=np.int64))
    return (dunit(j).T@a).tocsr()
from itertools import permutations
@cache
def e3(label,cnf,x):
    y=csr_matrix((165,352),dtype=np.int64)
    for a,b,c in set(permutations(x)):y+=dunit(b).T@Y(label,cnf,a,c)
    y.eliminate_zeros();return y
def coefficient(x,q,v,r):
    col=[1]+[0]*r
    for i in x:col=[q[i]*t+(v[i]*col[j-1] if j else 0) for j,t in enumerate(col)]
    return col
def ends3(label,cnf,q,v):
    ids=[i for i in range(11) if q[i] or v[i]]
    A=[csr_matrix((165,352),dtype=np.int64) for _ in range(3)]
    for x in combinations_with_replacement(ids,3):
        Z=e3(label,cnf,x)
        for i,num in enumerate(coefficient(x,q,v,2)):
            if num:A[i]+=int(num)*Z
    return jets(*A)
def traces(path,label,q,cnf):
    hs,pol,ferm,S=raw_fields(1,*cnf)
    dirs=[(add(unit(11,i),scale(s,unit(11,5+i))),s) for i in range(5) for s in (-1,1)]+[(unit(11,10),2)]
    z=0
    for i,(v,w) in enumerate(dirs):
        p,spin,M=jet_chain(path,q,v,False,jets(free()[0]),hs,pol,ferm,S,2)
        assert spin and p==add(q,scale(-1,hs[label]))
        z+=w*ppair(pT(M),ends3(label,cnf,q,v),2)
        if i==0:
            E=sum((int(q[i])*e1(label,cnf,i) for i in range(5)),csr_matrix((165,352),dtype=np.int64))
            z1=zpair(zt(M[0]),zm(E))
    # z = Delta_q on E3(q) M(q); sum w*vv^t=2 eta and [t²]=D²/2.
    return z1,z
def main():
    label=1;path=(2,9,6,3,5,4,7,0,8);cnf=(0,0,0);q=(1,3,-2,1,2)+(0,)*6
    if len(sys.argv)>1:label=int(sys.argv[1]);path=tuple(map(int,sys.argv[2].split(',')))
    st=perf_counter();z=traces(path,label,q,cnf)
    print(json.dumps(dict(label=label,path=path,q=q,short_loop_trace=str(z[0]),long_laplacian=str(z[1]),elapsed=perf_counter()-st),indent=2))
if __name__=='__main__':main()

