"""C3.3(iii) (track C): exact check of the CK operator R^a in A's frame: (lambda g_ab lambda)[Q, R^b] = 0.

Q = lambda D + s,  s = r d/dlambdabar;  D = d_theta - 1/2 (g theta) k (BSG normalisation, {D,D} = -g k).
R^a = c0 R0 + c1 R1 + cK1 K1 + cK2 K2 with (unit tensors, A's frame, M = (lb g lb), P = (lb g r), V = (l g^(5) l)):
  R0 = eta^-1 M^{ab} d_b,   R1 = -eta^-2 (M^{ab}P^{cd} - P^{ab}M^{cd}) (l g_bcd D)               [Karlsson 4.4b, L1]
  K1 = eta^-3 L2^{ab,cd,ef} V_{bcdei} eta_fj N^{ij},  K2 = eta^-3 L2^{ab,cd,ef} eta_f[b V_cde]ij N^{ij},
  L2 = sum over permutations of the three pairs (sign) of M P P;  N^{ij} = (l g^ij w).
Also Cederwall 1001.0112 forms: R1C = -eta^-2 M^{ab}P^{cd}(l g_bcd D); CW3 = {s, eta^-2 M P}(l g_bcd w);
CW1 = -16 eta^-3 M^{a[b} P^{cd} P^{e]f} (l g_fb l)(l g_cde w);  C1, C2 = his N-forms.
[Q, R] is split by r-degree: r^1 (R0 vs R1, via {lambda D, l g D} = -(l g^e u) k_e), r^2 ((s c_1)(l g D) vs
[lambda D, N] = -(N lambda) D, [lambda D, (l g w)] = -(l g D)), r^3 ((s c_2) N).  After contraction with
(lambda g_xa lambda) every degree must vanish: exact linear algebra mod P at random pure (lambda, lambdabar),
random r in R_lambdabar (alternating r-slots), random k.  The null space fixes all relative coefficients.
Conventions/sign readings of the two papers are not imported: only magnitudes and ratios are compared.
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import itertools, json, time
import numpy as np
import C0003_superfields as SF, C0002_kernels as K
from flint import nmod_mat
G=SF.G; C=SF.C; S=SF.S; ETA=SF.ETA; AX=range(11)
P=SF.PRIMES[int(_os.environ.get('CPRIME', '0'))]
inv=lambda x: pow(int(x)%P,P-2,P)
def bil2(x,y):
    M=np.zeros((11,11),dtype=np.int64)
    for a,b in itertools.combinations(AX,2):
        v=-int(x.dot(C).dot(G[a]).dot(G[b]).dot(y)); M[a,b]=v; M[b,a]=-v
    return M%P
E2=np.outer(ETA,ETA)
def low2(T): return (T*E2)%P
def one_point(seed):
    rng=np.random.default_rng(seed)
    lam=SF.randpure(rng); lb=SF.randpure(rng)
    rb=K.r_basis(lb)
    sl=[sum(int(rng.integers(-3,4))*v for v in rb) for _ in range(3)]
    k=rng.integers(-3,4,11)
    Ll=bil2(lam,lam); LLlow=low2(Ll)
    M=bil2(lb,lb); eta=int(np.sum(Ll*low2(M))%P)
    if eta==0: return None
    ie=inv(eta)
    Pm=[bil2(lb,s) for s in sl]; B=[[bil2(s,t) for t in sl] for s in sl]
    dE=[int(np.sum(Ll*low2(2*p))%P) for p in Pm]
    lbr=[int(lb.dot(C).dot(s))%P for s in sl]         # (lbar r)
    U3=np.zeros((11,11,11,32),dtype=np.int64)
    for b,c,d in itertools.permutations(AX,3):
        U3[b,c,d]=(SF.LU((b,c,d)).T.dot(lam)*ETA[b]*ETA[c]*ETA[d])%P
    W2=np.zeros((11,11,32),dtype=np.int64)          # w^{ij} upper; lower version Wl
    for i,j in itertools.permutations(AX,2):
        W2[i,j]=SF.LU((i,j)).T.dot(lam)%P
    Wl=(W2*E2[:,:,None])%P
    V=np.zeros((11,)*5,dtype=np.int64)
    for idx in itertools.combinations(AX,5):
        x=int(lam.dot(SF.LL(idx)).dot(lam))*int(np.prod([ETA[t] for t in idx]))
        for p in itertools.permutations(range(5)):
            V[tuple(idx[q] for q in p)]=SF.psign(list(p))*x
    V%=P
    Vup=V.copy()   # V with last two indices raised for C2: V_{bcd}^{ef} = V_{bcdef} eta^e eta^f
    Vup=(V*ETA[None,None,None,:,None]*ETA[None,None,None,None,:])%P
    Vg=(V*ETA[None,None,None,None,:])%P               # V_{bcde}^{g}
    lC=lam.dot(C)
    Kt=np.zeros((11,11,11),dtype=np.int64)
    for c,d,e in itertools.permutations(AX,3):
        Kt[c,d,e]=(-sum(int(k[x])*int(lC.dot(G[x]).dot(U3[c,d,e])) for x in AX))%P
    sh=lambda v: (np.tensordot(LLlow,v,axes=([1],[0])))%P
    # ---- R1 variants: coefficient tensors c^{ab,cd}(lbar; r) (contracted with gamma_{bcd} D)
    def L1K(Mx,Px): return (np.einsum('ab,cd->abcd',Mx,Px)-np.einsum('ab,cd->abcd',Px,Mx))%P
    def L1C(Mx,Px): return np.einsum('ab,cd->abcd',Mx,Px)%P
    R1v={'R1K':L1K,'R1C':L1C}
    # ---- deg-1 rows
    dA0=(2*Pm[0]*ie - M*dE[0]%P*ie%P*ie)%P
    t0v=sh((dA0.dot(k%P))%P)
    deg1={'R0':t0v}
    for nm,f in R1v.items():
        deg1[nm]=sh((np.einsum('abcd,bcd->a',f(M,Pm[0]),Kt)%P)*ie%P*ie%P)
    # ---- deg-2: R1 derivative vectors
    def dc1(f,s,t):
        L=f(M,Pm[t]); dL=(f(2*Pm[s]%P,Pm[t])+f(M,B[s][t]))%P
        return (2*pow(ie,3,P)*dE[s]%P*L - ie*ie%P*dL)%P     # d_s[-eta^-2 L](t)
    deg2={}
    for nm,f in R1v.items():
        X=(dc1(f,0,1)-dc1(f,1,0))%P
        # R1 enters as -c1 eta^-2 L (lgD); (r d c_1)(uD): vector sum
        deg2[nm]=sh(np.einsum('abcd,bcdx->ax',X,U3)%P)
    # R2 candidates: coefficient [a, (vector)] built for ordered slots (s,t); alternating = Z(s,t)-Z(t,s)
    def L2K(X1,X2,X3):
        out=np.zeros((11,)*6,dtype=np.int64); sl3=(X1,X2,X3)
        for perm in itertools.permutations(range(3)):
            A_,B_,C_=(sl3[perm[0]],sl3[perm[1]],sl3[perm[2]])
            out=(out+SF.psign(list(perm))*np.einsum('abcd,ef->abcdef',np.einsum('ab,cd->abcd',A_,B_)%P,C_))%P
        return out
    def vecK1(L):   # L^{ab,cd,ef} V_{bcdei} eta_fj N^{ij} -> vector sum_ij coef * w^{ij}
        X=np.einsum('aqf,qi->afi',L.reshape(11,11**4,11),V.reshape(11**4,11))%P
        X=(X*ETA[None,:,None])%P            # j=f lowered: coefficient of N^{i f}? eta_fj N^{ij} = N^{i}_f
        return np.einsum('afi,ifx->ax',X,W2)%P
    def vecK2(L):
        q=inv(4); out=np.zeros((11,11,11),dtype=np.int64)
        for pos,sg in ((1,1),(2,-1),(3,1),(4,-1)):
            # f contracted with index at position pos of (b,c,d,e) via eta; V gets the remaining three + ij
            Ld=np.einsum('abcdef,f->abcdef',L,ETA)%P
            idx='abcde'
            sub=['b','c','d','e']; fidx=sub[pos-1]
            rest=''.join(x for x in sub if x!=fidx)
            expr='abcde'+fidx.replace(fidx,'')  # placeholder
            # take diagonal f = fidx
            Ldiag=np.einsum('abcde'+fidx+'->abcde',Ld)%P
            out=(out+sg*np.einsum('abcde,'+rest+'ij->aij',Ldiag,V))%P
        out=out*q%P
        return np.einsum('aij,ijx->ax',out,W2)%P
    def vecC1(Mx,P1,P2):  # M^{ab} P1^{cd} P2^{ef} V_{bcde}^{g} N_{fg}
        X=np.einsum('abcd,ef->abcdef',np.einsum('ab,cd->abcd',Mx,P1)%P,P2)%P
        Y=np.einsum('aqf,qg->afg',X.reshape(11,11**4,11),Vg.reshape(11**4,11))%P
        return np.einsum('afg,fgx->ax',Y,Wl)%P
    def vecC2(Mx,P1,lbr2):  # M^{ab} P1^{cd} (lbar r) V_{bcd}^{ef} N_{ef}
        X=np.einsum('ab,cd->abcd',Mx,P1)%P
        Y=np.einsum('aq,qef->aef',X.reshape(11,11**3),Vup.reshape(11**3,11,11))%P
        return np.einsum('aef,efx->ax',Y,Wl)%P*lbr2%P
    i3=pow(ie,3,P)
    def alt2(fn):  # alternating over slots 0,1
        return (fn(0,1)-fn(1,0))%P
    deg2['K1']=sh((-alt2(lambda s,t: vecK1(L2K(M,Pm[s],Pm[t])))*i3)%P)
    deg2['K2']=sh((-alt2(lambda s,t: vecK2(L2K(M,Pm[s],Pm[t])))*i3)%P)
    deg2['C1']=sh((-alt2(lambda s,t: vecC1(M,Pm[s],Pm[t])))*i3%P)
    deg2['C2']=sh((-alt2(lambda s,t: vecC2(M,Pm[s],lbr[t])))*i3%P)
    Lllow=LLlow
    def antis4(X):  # antisymmetrise X[a,b,c,d,e,f] over b,c,d,e (unit weight)
        out=np.zeros_like(X)
        for perm in itertools.permutations(range(4)):
            axes=[0]+[1+perm[i] for i in range(4)]+[5]
            out=(out+SF.psign(list(perm))*np.transpose(X,axes))%P
        return out*inv(24)%P
    def coefCW1(Mx,P1,P2):   # -16 (lb g^{a[b} lb)(lb g^{cd} r)(lb g^{e]f} r)(l g_{fb} l) -> coefficient of (l g_cde w): [a,c,d,e]
        X=antis4(np.einsum('abcd,ef->abcdef',np.einsum('ab,cd->abcd',Mx,P1)%P,P2)%P)
        Y=np.einsum('abcdef,fb->acde',X,Lllow)%P
        return (-16*Y)%P
    def coefCW3(s,t,Mx,Pm_,eta_,phi):  # 2[eta P_s^{ab} - 2 phi_s M^{ab}] P_t^{cd} -> [a,b,c,d] (contract b,c,d with u_bcd)
        return (2*(eta_*(np.einsum('ab,cd->abcd',Pm_[s],Pm_[t])%P)%P - 2*phi[s]*(np.einsum('ab,cd->abcd',Mx,Pm_[t])%P)%P))%P
    phi=[int(np.sum(p*LLlow)%P) for p in Pm]
    vu1=lambda Y: np.einsum('acde,cdex->ax',Y,U3)%P
    vu3=lambda Y: np.einsum('abcd,bcdx->ax',Y,U3)%P
    deg2['CW1']=sh((-alt2(lambda s,t: vu1(coefCW1(M,Pm[s],Pm[t]))))*i3%P)
    deg2['CW3']=sh((-alt2(lambda s,t: vu3(coefCW3(s,t,M,Pm,eta,phi))))*i3%P)
    # ---- deg-3: (r d c_2) N, vector sum_ij coef w
    def d3(builder):
        tot=None
        for perm in itertools.permutations(range(3)):
            s,t,u=perm
            v=builder(s,t,u)
            v=SF.psign(list(perm))*v%P
            tot=v if tot is None else (tot+v)%P
        return sh(tot)
    def dK(vec):   # derivative along s of eta^-3 * vec(L2K(M,P_t,P_u))
        def b(s,t,u):
            L=L2K(M,Pm[t],Pm[u]); dL=(L2K(2*Pm[s]%P,Pm[t],Pm[u])+L2K(M,B[s][t],Pm[u])+L2K(M,Pm[t],B[s][u]))%P
            return ((-3*pow(ie,4,P)*dE[s])%P*vec(L)+i3*vec(dL))%P
        return b
    deg3={'K1':d3(dK(vecK1)),'K2':d3(dK(vecK2))}
    def bC1(s,t,u):
        v=vecC1(M,Pm[t],Pm[u]); dv=(vecC1(2*Pm[s]%P,Pm[t],Pm[u])+vecC1(M,B[s][t],Pm[u])+vecC1(M,Pm[t],B[s][u]))%P
        return ((-3*pow(ie,4,P)*dE[s])%P*v+i3*dv)%P
    def bC2(s,t,u):
        v=vecC2(M,Pm[t],lbr[u]); dlbr=int(sl[s].dot(C).dot(sl[u]))%P   # d_s (lbar r_u) = (s r_u)
        dv=(vecC2(2*Pm[s]%P,Pm[t],lbr[u])+vecC2(M,B[s][t],lbr[u])+vecC2(M,Pm[t],dlbr))%P
        return ((-3*pow(ie,4,P)*dE[s])%P*v+i3*dv)%P
    deg3['C1']=d3(bC1); deg3['C2']=d3(bC2)
    return deg1,deg2,deg3


def rat(x, P, bound=2000):
    x %= P
    for d in range(1, bound):
        v = x * d % P
        if v < bound:
            return '%d/%d' % (v, d) if d > 1 else str(v)
        if P - v < bound:
            return '-%d/%d' % (P - v, d) if d > 1 else str(-(P - v))
    return None


def b0_normalisation(trials=4, seed=9):
    """r^0 part of {Q, b} = box for b0 = 1/2 eta^-1 (lb g_ab lb)(l g^ab g^i D) d_i (exact rationals):
    {lambda D, b0} = c k^2; the D-vector ordering g^i g^ab lambda gives c = -1/2 (BSG {D,D} = -g k), i.e. -box
    once {D,D} = -2 g k (the normalisation also implied by the R0:R1 ratio); the other ordering is not ~ k^2."""
    from fractions import Fraction as Fr
    rng = np.random.default_rng(seed)

    def bil2x(x, y):
        Mx = np.zeros((11, 11), dtype=object)
        for a, b in itertools.combinations(AX, 2):
            v = -int(x.dot(C).dot(G[a]).dot(G[b]).dot(y))
            Mx[a, b], Mx[b, a] = v, -v
        return Mx
    out = []
    for _ in range(trials):
        lam = SF.randpure(rng); lb = SF.randpure(rng)
        Ml = bil2x(lb, lb) * np.outer(ETA, ETA).astype(object)
        eta = Fr(int(np.sum(bil2x(lam, lam) * Ml)))
        if eta == 0:
            continue
        k = rng.integers(-3, 4, 11)
        k2 = int(sum(ETA[a] * k[a] * k[a] for a in AX))
        lC = lam.dot(C)
        res = {}
        for name, order in (('g^i g^ab lam', 0), ('g^ab g^i lam', 1)):
            tot = 0
            for a, b in itertools.permutations(AX, 2):
                if Ml[a, b] == 0:
                    continue
                for i in AX:
                    if k[i] == 0:
                        continue
                    u = G[i].dot(G[a]).dot(G[b]).dot(lam) if order == 0 else G[a].dot(G[b]).dot(G[i]).dot(lam)
                    tot += int(Ml[a, b]) * int(k[i]) * (-sum(int(k[e]) * int(lC.dot(G[e]).dot(u)) for e in AX))
            res[name] = str(Fr(tot, 2) / eta / k2) if k2 else None
        out.append(dict(k2=k2, ratio_to_k2=res))
    return out


def main(seeds=(1, 2, 3, 4)):
    t0 = time.time()
    cols = {}
    rows = {1: [], 2: [], 3: []}
    names = {1: ['R0', 'R1K', 'R1C'], 2: ['R1K', 'R1C', 'K1', 'K2', 'C1', 'C2', 'CW1', 'CW3'], 3: ['K1', 'K2', 'C1', 'C2']}
    used = 0
    for seed in seeds:
        r = one_point(seed)
        if r is None:
            continue
        used += 1
        for deg, d in zip((1, 2, 3), r):
            n0 = names[deg][0]
            for idx in range(d[n0].size):
                row = [int(d[n].reshape(-1)[idx]) for n in names[deg]]
                if any(row):
                    rows[deg].append(row)
    out = dict(points=used, prime=P)
    for deg in (1, 2, 3):
        A = nmod_mat(rows[deg], P)
        R, rk = A.rref()
        out['deg%d' % deg] = dict(columns=names[deg], rows=len(rows[deg]), rank=rk,
                                 rref=[[rat(int(R[i, j]), P) for j in range(len(names[deg]))] for i in range(rk)])
    # Karlsson system: unknowns (c0, c1K, cK1, cK2)
    big = []
    for row in rows[1]:
        big.append([row[0], row[1], 0, 0])
    for row in rows[2]:
        big.append([0, row[0], row[2], row[3]])
    for row in rows[3]:
        big.append([0, 0, row[0], row[1]])
    A = nmod_mat(big, P)
    R, rk = A.rref()
    # null space (1-dim expected): c0 = 1
    sol = None
    if rk == 3:
        sol = [1] + [(-int(R[i, 0])) % P for i in range(1, 3)]
        # generic: solve from rref with free variable c0 = column 0? rref pivots should be on columns 0,1,2 with column 3 free
    piv = []
    for i in range(rk):
        for j in range(4):
            if int(R[i, j]):
                piv.append(j)
                break
    free = [j for j in range(4) if j not in piv]
    ns = None
    if len(free) == 1:
        f = free[0]
        vec = [0] * 4
        vec[f] = 1
        for i, pj in enumerate(piv):
            vec[pj] = (-int(R[i, f])) % P
        inv0 = pow(vec[0], P - 2, P) if vec[0] else None
        ns = [rat(v * inv0 % P, P) for v in vec] if inv0 else [rat(v, P) for v in vec]
    out['karlsson_system'] = dict(unknowns=['c0 (R0)', 'c1 (R1, L1 = MP-PM)', 'cK1', 'cK2'], rank=rk, pivots=piv,
                                  null_space_normalised_c0_1=ns,
                                  ratio_cK2_over_cK1=None if ns is None else ns)
    out['b0_normalisation'] = b0_normalisation()
    out['runtime_s'] = round(time.time() - t0, 1)
    return out


if __name__ == '__main__':
    res = main()
    print(json.dumps(res, indent=1))
    json.dump(res, open('C0003-Roperator.json', 'w'), indent=1)
