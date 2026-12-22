"""C3.3(iv) (track C): the CK b-ghost through order r^1, derived and checked exactly from {Q, b} = box.

Q = q + s, q = lambda D (BSG D: {D,D} = -g k), s = r d/dlambdabar.  b = b0 + b1 + ..., b_n of order r^n.
r^0: {q, b0} = c box for b0 = 1/2 eta^-1 (lb g_ab lb)(l g^ab g^i D) d_i (c = -1/2; C0003_Roperator.b0_normalisation).
r^1: {q, b1} + {s, b0} = 0.  Ansatz: b1 = eta^-2 sum_t c_t O_t over 24 candidate structures built from
T = M (x) P or P (x) M (M = (lb g lb), P = (lb g r), lower indices) and its trace (MP)_ad:
  two-D:  A13 (l g^a D)(l g^bcd D), A31 (reversed), A22 (l g^ab D)(l g^cd D), A22x (crossed), T11, T20, T02 (traces);
  N-terms: N1 (l g^abc_ij l) N^di d^j, N7, N8 (l g^abc_ij l) N^ij d^d, N3 (scalar N), N6 (MP)_ad (l g^ad_ijk l) N^ij d^k.
{q, c X Y} = c[kappa(x) Y - kappa(y) X], kappa(v) = (lambda g^e v) k_e;  {q, c N^ij d} = c (N^ij lambda) . D k.
The r^1 identity is a vector identity in the D-direction; exact linear algebra mod P over random pure (lambda, lambdabar),
r in R_lambdabar, k.  The null space (b0 coefficient 1) determines b1 within the candidate span.
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import itertools, json, time
import numpy as np
import C0003_superfields as SF, C0002_kernels as K
from flint import nmod_mat
G=SF.G; C=SF.C; ETA=SF.ETA; AX=range(11); P=SF.PRIMES[int(_os.environ.get('CPRIME', '0'))]
inv=lambda x: pow(int(x)%P,P-2,P)
t0=time.time()
def bil2(x,y):
    M=np.zeros((11,11),dtype=np.int64)
    for a,b in itertools.combinations(AX,2):
        v=-int(x.dot(C).dot(G[a]).dot(G[b]).dot(y)); M[a,b]=v; M[b,a]=-v
    return M%P
E2=np.outer(ETA,ETA); low2=lambda T:(T*E2)%P
def mm(*args):  # einsum with reduction after each pairwise product
    return np.einsum(*args)%P
def point(seed):
    rng=np.random.default_rng(seed)
    lam=SF.randpure(rng); lb=SF.randpure(rng)
    rb=K.r_basis(lb); s=sum(int(rng.integers(-3,4))*v for v in rb)
    k=rng.integers(-3,4,11)%P
    Ll=bil2(lam,lam); M=bil2(lb,lb); Ps=bil2(lb,s)
    eta=int(np.sum(Ll*low2(M))%P)
    if eta==0: return None
    ie=inv(eta); phi=int(np.sum(Ll*low2(Ps))%P); deta=2*phi%P
    lC=lam.dot(C)%P
    Ml=low2(M); Pl=low2(Ps)           # lower indices
    # vectors (upper spinor) with lower vector indices where contracted against lower T: x_a lower = eta_a G^a lam
    x=np.array([ (G[a].dot(lam)*ETA[a])%P for a in AX])                     # (l g_a D) vector, index lower
    xu=np.array([ G[a].dot(lam)%P for a in AX])                             # upper
    w=np.zeros((11,11,32),dtype=np.int64); wl=np.zeros((11,11,32),dtype=np.int64)
    for a,b in itertools.permutations(AX,2):
        w[a,b]=SF.LU((a,b)).T.dot(lam)%P; wl[a,b]=w[a,b]*ETA[a]*ETA[b]%P
    y=np.zeros((11,11,11,32),dtype=np.int64); yl=np.zeros_like(y)
    for a,b,c in itertools.permutations(AX,3):
        y[a,b,c]=SF.LU((a,b,c)).T.dot(lam)%P; yl[a,b,c]=y[a,b,c]*ETA[a]*ETA[b]*ETA[c]%P
    V5=np.zeros((11,)*5,dtype=np.int64)
    for idx in itertools.combinations(AX,5):
        xx=int(lam.dot(SF.LL(idx)).dot(lam))
        for p in itertools.permutations(range(5)):
            V5[tuple(idx[q] for q in p)]=SF.psign(list(p))*xx
    V5%=P
    kap=lambda v: (np.tensordot(v, (sum(int(k[e])*(C.dot(G[e]).T.dot(lam)) for e in AX))%P, axes=([-1],[0])))%P  # (lam C G^e v) k_e
    # careful: (lam C G^e v) = v . (G^e^T C^T lam) ; C^T=-C -> use explicit
    ke=np.zeros(32,dtype=np.int64)
    for e in AX:
        ke=(ke+int(k[e])*(lC.dot(G[e])%P))%P
    kap=lambda v: (np.tensordot(v,ke,axes=([-1],[0])))%P
    kup=(ETA*k)%P
    cols={}
    # b0 part: {s,b0} = 1/2 s(eta^-1 M_ab) (l g^ab g^i D) k_i
    sM=(-ie*ie%P*deta%P*Ml + 2*ie*Pl)%P
    V0=np.zeros(32,dtype=np.int64)
    for a,b in itertools.permutations(AX,2):
        if sM[a,b]==0: continue
        for i in AX:
            if k[i]==0: continue
            u=G[i].dot(G[a]).dot(G[b]).dot(lam)%P
            V0=(V0+int(sM[a,b])*int(k[i])%P*u)%P
    cols['b0']=V0*inv(2)%P
    i2=ie*ie%P
    T={'MP':mm('ab,cd->abcd',Ml,Pl),'PM':mm('ab,cd->abcd',Pl,Ml)}
    T2={'MP':mm('ab,bc->ac',Ml,(Pl*ETA[:,None])%P),'PM':mm('ab,bc->ac',Pl,(Ml*ETA[:,None])%P)}   # (M P)_{ac} = M_ab eta^bb P_bc
    def twoD(coefX, X, Y):   # sum coef * [kap(X) Y - kap(Y) X]; X,Y arrays (...,32) matched with coef
        kX=kap(X); kY=kap(Y)
        return ( np.tensordot(coefX*kX%P, Y, axes=(list(range(coefX.ndim)),list(range(coefX.ndim)))) - np.tensordot(coefX*kY%P, X, axes=(list(range(coefX.ndim)),list(range(coefX.ndim)))) )%P
    for nm in ('MP','PM'):
        Tt=T[nm]; Tr=T2[nm]
        # A: (l g^a D)(l g^bcd D): X_{abcd} = xu[a], Y = y[b,c,d]  (T lower contracted with upper gammas)
        X=np.broadcast_to(xu[:,None,None,None,:],(11,11,11,11,32)); Y=np.broadcast_to(y[None],(11,11,11,11,32))
        cols['A13'+nm]=twoD(Tt,X,Y)*i2%P
        cols['A31'+nm]=twoD(Tt,Y,X)*i2%P
        # (l g^ab D)(l g^cd D)
        X=np.broadcast_to(w[:,:,None,None,:],(11,11,11,11,32)); Y=np.broadcast_to(w[None,None],(11,11,11,11,32))
        cols['A22'+nm]=twoD(Tt,X,Y)*i2%P
        # (l g^ac D)(l g^bd D)
        X=np.transpose(np.broadcast_to(w[:,:,None,None,:],(11,11,11,11,32)),(0,2,1,3,4)); Y=np.transpose(np.broadcast_to(w[None,None],(11,11,11,11,32)),(0,2,1,3,4))
        cols['A22x'+nm]=twoD(Tt,X,Y)*i2%P
        # trace patterns with Tr_{ac}: (l g^a D)(l g^c D), (l g^ac D)(l D), (l D)(l g^ac D)
        X=np.broadcast_to(xu[:,None,:],(11,11,32)); Y=np.broadcast_to(xu[None],(11,11,32))
        cols['T11'+nm]=twoD(Tr,X,Y)*i2%P
        lamv=np.broadcast_to(lam%P,(11,11,32))
        cols['T20'+nm]=twoD(Tr,w,lamv)*i2%P
        cols['T02'+nm]=twoD(Tr,lamv,w)*i2%P
        # N-terms: {q, c N..} -> c (vector) k ; N^{ij} vector w[i,j] (upper ij), scalar N -> lam
        # N1: T_{ab,cd} V5^{abc}_{ij} N^{di} d^j  (V5 indices a,b,c upper i,j lower)
        V5l=(V5*ETA[None,None,None,:,None]*ETA[None,None,None,None,:])%P
        X1=mm('abcd,abcij->dij',Tt,V5l); X1=mm('dij,j->di',X1,kup); cols['N1'+nm]=mm('di,dix->x',X1,w)*i2%P
        # N7: T V5^{abcd}_i N^{ij} k_j
        V5i=(V5*ETA[None,None,None,None,:])%P
        X7=mm('abcd,abcdi->i',Tt,V5i); cols['N7'+nm]=mm('i,j,ijx->x',X7,k%P,w)*i2%P
        # N8: T_{ab,cd} V5^{abc}_{ij} N^{ij} d^d
        X8=mm('abcd,abcij->dij',Tt,V5l); X8=mm('dij,d->ij',X8,kup); cols['N8'+nm]=mm('ij,ijx->x',X8,w)*i2%P
        # N3: T V5^{abcdj} N k_j -> lam
        X3=int(mm('abcd,abcdj,j->',Tt,V5,k%P)); cols['N3'+nm]=X3*lam%P*i2%P
        # N6: Tr_{ad} V5^{ad}_{ijk} N^{ij} k^k  (indices i,j,k lower)
        V5ll=(V5*ETA[None,None,:,None,None]*ETA[None,None,None,:,None]*ETA[None,None,None,None,:])%P
        X6=mm('ad,adijk->ijk',Tr,V5ll); X6=mm('ijk,k->ij',X6,kup); cols['N6'+nm]=mm('ij,ijx->x',X6,w)*i2%P
    return cols


def rat(x, bound=500):
    for d in range(1, bound):
        v = x * d % P
        if v < bound:
            return '%d/%d' % (v, d) if d > 1 else str(v)
        if P - v < bound:
            return '-%d/%d' % (P - v, d) if d > 1 else '-%d' % (P - v)
    return '?'


def main(seeds=(1, 2, 3, 4, 5, 6)):
    names = None
    rows = []
    used = 0
    for seed in seeds:
        c = point(seed)
        if c is None:
            continue
        used += 1
        if names is None:
            names = list(c)
        for xi in range(32):
            row = [int(c[n][xi]) for n in names]
            if any(row):
                rows.append(row)
    A = nmod_mat(rows, P)
    R, rk = A.rref()
    piv = []
    for i in range(rk):
        for j in range(len(names)):
            if int(R[i, j]):
                piv.append(j)
                break
    free = [j for j in range(len(names)) if j not in piv]
    vanishing, relations, solutions = [], [], []
    for f in free:
        vec = [0] * len(names)
        vec[f] = 1
        for i, pj in enumerate(piv):
            vec[pj] = (-int(R[i, f])) % P
        if vec[0]:
            iv = pow(vec[0], P - 2, P)
            solutions.append({names[j]: rat(vec[j] * iv % P) for j in range(len(names)) if vec[j]})
        else:
            sup = {names[j]: rat(vec[j]) for j in range(len(names)) if vec[j]}
            (vanishing if len(sup) == 1 else relations).append(sup)
    return dict(prime=P, points=used, candidates=names, rows=len(rows), rank=rk, b0_is_pivot=0 in piv,
                identically_zero_candidates=[list(v)[0] for v in vanishing], relations=relations,
                b1_solutions_with_b0_coefficient_1=solutions,
                reading='b1 = -eta^-2 L1 (l g^a D)(l g^bcd D) - eta^-2 L1 (l g^abc_ij l) N^di d^j '
                        '- 1/3 eta^-2 L1 (l g^abc_ij l) N^ij d^d + 2/3 eta^-2 (MP)_ad (l g^ad_ijk l) N^ij d^k, L1 = MP - PM')


if __name__ == '__main__':
    t0 = time.time()
    res = main()
    res['runtime_s'] = round(time.time() - t0, 1)
    print(json.dumps(res, indent=1))
    json.dump(res, open('C0003-bghost.json', 'w'), indent=1)
