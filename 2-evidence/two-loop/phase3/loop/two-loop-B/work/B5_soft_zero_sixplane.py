"""Restriction of the N=0 Killing scalar to two actual six-plane top origins."""
from B5_soft_four_grav import *
from B5_soft_clifford_modules import B
from flint import fmpz_mat,fmpq_mat
from itertools import combinations
def rank(z):return fmpz_mat(z.tolist()).rank()
def center(z):return (z+P//2)%P-P//2
def matrix(g):
    ms=[leg('large',d,g) for d in range(5 if g==5 else 3)]
    Cs=[center(z.C) for z in ms];Ds={}
    for d in range(1,len(ms)):
        D=center(np.array([ms[d-1].extract(q@ms[d].C) for q in ms[d].rawD]))
        assert all(np.array_equal(Cs[d-1]@a,q@Cs[d]) for a,q in zip(D,ms[d].rawD))
        Ds[d]=D
    basis=[(d,i,j) for d in range(len(ms)) if 4-d<len(ms) for i,u in enumerate(ms[d].weights) for j,v in enumerate(ms[4-d].weights) if not np.any(u+v)]
    ix={b:i for i,b in enumerate(basis)}
    cols=[]
    for d in range(len(ms)):
        e=5-d
        if e>=len(ms):continue
        for i,u in enumerate(ms[d].weights):
            for j,v in enumerate(ms[e].weights):
                for o in np.flatnonzero(np.all(W+u+v==0,axis=1)):
                    z=np.zeros(len(basis),np.int64)
                    if d:
                        for k in np.flatnonzero(Ds[d][o,:,i]):z[ix[d-1,k,j]]+=Ds[d][o,k,i]
                    if e:
                        for k in np.flatnonzero(Ds[e][o,:,j]):z[ix[d,i,k]]+=(-1)**d*Ds[e][o,k,j]
                    if np.any(z):cols.append(z)
    m=np.array(cols).T if cols else np.zeros((len(basis),0),np.int64)
    C0=center(leg('large',2,7).C);pairs=list(combinations(range(8),2))
    b2=np.array([[B[i,k]*B[j,l]-B[i,l]*B[j,k] for k,l in pairs] for i,j in pairs])
    G=fmpq_mat((C0.T@b2@C0).tolist());J=center(ms[2].extract(C0))
    assert np.array_equal(Cs[2]@J,C0)
    y=fmpq_mat(J.tolist())*G.inv()*fmpq_mat(J.T.tolist())
    y,den=y.numer_denom();v=np.array([int(y[i,j]) if d==2 else 0 for d,i,j in basis])
    A=rank(m) if len(cols) else 0;E=rank(np.column_stack((m,v)))
    print('transverse group',g,'t2/t2 sizes',len(Cs[2].T),'tested columns',m.shape,'rank before/after Killing',A,E,'denominator',den,flush=True)
    return A,E
if __name__=='__main__':
    print('11D',matrix(7),'fixed plane',matrix(5))

