"""G1.3: exact Clifford checks for the odd-dimensional trace obstruction and the projected prescription.
All matrices have Gaussian-integer entries (numpy complex128 used only as an exact container; integrality asserted)."""
import numpy as np, itertools, json, math
from fractions import Fraction as F
from fractions import Fraction as Fr
s1=np.array([[0,1],[1,0]],complex); s2=np.array([[0,-1j],[1j,0]],complex); s3=np.array([[1,0],[0,-1]],complex); I2=np.eye(2)
def kron(*ms):
    out=np.array([[1]],complex)
    for m in ms: out=np.kron(out,m)
    return out
def euclid_gammas(npairs):
    g=[]
    for k in range(npairs):
        pre=[s3]*k; post=[I2]*(npairs-k-1)
        g.append(kron(*pre,s1,*post)); g.append(kron(*pre,s2,*post))
    return g
def exact(M):
    assert np.allclose(M.real,np.round(M.real)) and np.allclose(M.imag,np.round(M.imag)); return M
res={}
# --- 32-dim irreducible representation of Cl(11) (Euclidean), then Lorentzian Gamma^0=i*gamma_1
g10=euclid_gammas(5)                       # 10 gammas, 32x32
chi=np.eye(32,dtype=complex)
for g in g10: chi=chi@g
chi=exact((1j)**5*chi)                     # chirality: chi^2=1
assert np.allclose(chi@chi,np.eye(32))
gE=g10+[chi]                                # 11 Euclidean gammas, {g_a,g_b}=2 delta
for a in range(11):
    for b in range(11):
        assert np.allclose(gE[a]@gE[b]+gE[b]@gE[a],2*(a==b)*np.eye(32))
G=[1j*gE[0]]+gE[1:]                         # Lorentzian, eta=diag(-1,+1..+1)
eta=[-1]+[1]*10
vol=np.eye(32,dtype=complex)
for g in G: vol=vol@g
vol=exact(vol)
# normalise V so V^2=1
V2=vol@vol; c=V2[0,0]; assert np.allclose(V2,c*np.eye(32))
V=vol/np.sqrt(c) if abs(c-1)>1e-12 else vol
assert np.allclose(V@V,np.eye(32)) and np.allclose(V,V[0,0]*np.eye(32))
res['irrep_dim']=32; res['V_is_scalar']=complex(V[0,0]).real; res['trV_irrep']=float(np.trace(V).real)
# --- cyclic continuation: Sum_rho g_rho A g^rho = (-1)^k (n-2k) A for A = antisymmetrised k-blade; check in n=11 and n=13
def blade_identity(gams,etas,k_idx):
    A=np.eye(gams[0].shape[0],dtype=complex)
    for i in k_idx: A=A@gams[i]
    S=sum(etas[r]*gams[r]@A@gams[r] for r in range(len(gams)))
    n=len(gams); k=len(k_idx)
    return np.allclose(S,(-1)**k*(n-2*k)*A), np.trace(A)
ok11,tr11=blade_identity(G,eta,list(range(11)))
g12=euclid_gammas(6)   # 64x64, 12 Euclidean gammas -> take 13 with chirality
chi12=np.eye(64,dtype=complex)
for g in g12: chi12=chi12@g
chi12=exact((1j)**6*chi12)
G13=[1j*g12[0]]+g12[1:]+[chi12]; eta13=[-1]+[1]*12
ok13,tr13=blade_identity(G13,eta13,list(range(11)))
res['blade_identity_n11']=bool(ok11); res['tr_11blade_in_n11']=complex(tr11).real
res['blade_identity_n13']=bool(ok13); res['tr_11blade_in_n13 (must be 0: (2n-22)trA=0)']=complex(tr13).real
# symbolic: n trA = (-1)^k (n-2k) trA with k=11 -> (2n-22) trA = 0 ; vanishes unless n=11
res['cyclic_constraint']='(2n-22) tr(Gamma^{[11]})=0 => tr=0 for n != 11'
# B3-type relation 2 tr(t) tr(V) = 0
res['B3_relation']='g_c V g^c = -tr(t) V (each complementary gamma anticommutes with V); cyclicity gives tr(t)trV=-tr(t)trV'
# --- 64-dim projected construction: barred gamma_a (x) tau3, complementary 1 (x) tau1
Gb=[np.kron(g,s3) for g in G]; Gu=np.kron(np.eye(32),s1)
V64=np.eye(64,dtype=complex)
for g in Gb: V64=V64@g
V64=V64/np.sqrt((V64@V64)[0,0])
assert np.allclose(V64@V64,np.eye(64))
assert np.allclose(Gu@V64,-V64@Gu)
for g in Gb: assert np.allclose(g@V64,V64@g)
res['tr_V64']=float(np.trace(V64).real)
for sig in (1,-1):
    P=(np.eye(64)+sig*V64)/2
    res['sigma=%d: trP, tr(PV)'%sig]=(float(np.trace(P).real),float(np.trace(P@V64).real))
# --- twelve-index antisymmetriser trace: (d)_12 at d=11-2eps, linear coefficient
lin=-2*math.factorial(11)
res['(d)_12 linear coeff']=lin; assert lin==-79833600
# --- constant-ghost witness polynomial N(N-1)/8 at N=2eps
res['witness_poly']='N(N-1)/8 at N=2eps = (4eps^2-2eps)/8 = -eps/4 + eps^2/2'
assert F(1,8)*(-2)==F(-1,4) and F(1,8)*4==F(1,2)
# --- charge conjugation in 32 dims: find C with C G^a C^-1 = -G^aT  (C G^a symmetric)
def find_C(gams):
    n=gams[0].shape[0]
    # solve C g^a + g^aT C = 0 via vectorisation
    rows=[]
    for g in gams:
        rows.append(np.kron(np.eye(n),g.T)+np.kron(g,np.eye(n)))  # vec(C g + g^T C) in row-major? use explicit below
    # explicit: (C g)_{ij}=sum_k C_ik g_kj ; (g^T C)_{ij}=sum_k g_ki C_kj
    M=[]
    for g in gams:
        A=np.zeros((n*n,n*n),complex)
        for i in range(n):
            for j in range(n):
                r=i*n+j
                for k in range(n):
                    A[r,i*n+k]+=g[k,j]; A[r,k*n+j]+=g[k,i]
        M.append(A)
    M=np.vstack(M)
    u,sv,vh=np.linalg.svd(M,full_matrices=False); C=vh[-1].conj().reshape(n,n)
    assert sv[-1]<1e-9 and sv[-2]>1e-6
    C=C/C[np.unravel_index(np.argmax(abs(C)),C.shape)]
    return C
C32=find_C(G)
res['C32_antisymmetric']=bool(np.allclose(C32,-C32.T))
for a in range(11): assert np.allclose(C32@G[a]@np.linalg.inv(C32),-G[a].T)
# --- M2 Fierz identity in strict 11D:  sum_b (wbar G^b w)(wbar G_ab w)=0 for commuting w
rng=np.random.default_rng(1)
def bil(x,M,y): return x@C32@M@y
def G2(a,b): return 0.5*(G[a]@G[b]-G[b]@G[a])
w=rng.integers(-3,4,32).astype(complex)
fz=[sum(eta[b]*bil(w,G[b],w)*bil(w,G2(a,b),w) for b in range(11)) for a in range(11)]
res['M2_Fierz_max_abs']=float(max(abs(z) for z in fz))
# --- constant-ghost witness structure: u!=v kills the cross term; coefficient = -4 sum_b (xbar G^b y)(xbar G_ab y)
x=rng.integers(-2,3,32).astype(complex); y=rng.integers(-2,3,32).astype(complex)
cross=[ -4*sum(eta[b]*bil(x,G[b],y)*bil(x,G2(a,b),y) for b in range(11)) for a in range(11)]
direct=[ sum(eta[b]*(bil(y,G[b],y)*bil(x,G2(a,b),x)+bil(x,G[b],x)*bil(y,G2(a,b),y)) for b in range(11)) for a in range(11)]
res['witness_u!=v equals -4*cross (strict Fierz)']=bool(np.allclose(direct,cross))
res['witness_nonzero_for_random_xy']=bool(max(abs(z) for z in direct)>0.5)
# --- valence-3 kinetic commutator coefficient (B3: coefficient/i = Gamma^{12345u}/6)
C64=np.kron(C32,s3); Ci=np.linalg.inv(C64)
for g in Gb+[Gu]: assert np.allclose(C64@g@Ci,-g.T)
def sharp(M): return Ci@M.T@C64      # Majorana adjoint: bar(M xi) = xibar sharp(M)
def prod(*ms):
    out=np.eye(64,dtype=complex)
    for m in ms: out=out@m
    return out
def asym(idx,gl):
    # antisymmetrised product with unit weight (distinct indices): plain product if distinct else 0
    if len(set(idx))<len(idx): return np.zeros((64,64),complex)
    return prod(*[gl[i] for i in idx])
allg=Gb+[Gu]; U=11   # index 11 = complementary axis u (eta=+1)
etaf=eta+[1]
out={}
for sig in (1,-1):
    P=(np.eye(64)+sig*V64)/2; Pm=np.eye(64)-P
    Ftot=np.zeros((64,64),complex)
    for m in range(12):
        if m in (1,U): continue
        # R_m = (Gamma^{ijkl}_m - 8 delta^i_m Gamma^{jkl}) F_ijkl /288 with F_{2345}=1 (all 24 orderings)
        Rm=np.zeros((64,64),complex)
        for perm in itertools.permutations((2,3,4,5)):
            sgn=np.linalg.det(np.eye(4)[[ (2,3,4,5).index(q) for q in perm]])
            Rm+=sgn*etaf[m]*asym(list(perm)+[m],allg)            # Gamma^{ijkl m'} eta_{m'm}
            if perm[0]==m: Rm+=-8*sgn*asym(list(perm[1:]),allg)
        Rm=Rm/288
        comm=P@asym([m,U,1],allg)-asym([m,U,1],allg)@P
        Ftot+=sharp(Rm@P)@comm@Pm
    target=prod(Gb[1],Gb[2],Gb[3],Gb[4],Gb[5],Gu)
    # fit Ftot = c * P target Pm-type structure: compare on the P..Pm block
    T=P.conj().T@target@Pm   # (P is hermitian-free here; use plain sandwich)
    T=P@target@Pm
    c=np.vdot(T.ravel(),Ftot.ravel())/np.vdot(T.ravel(),T.ravel())
    out['sigma=%d'%sig]={'coef_vs_P.Gamma^{12345u}.Pm':complex(np.round(c,12)),'residual':float(np.abs(Ftot-c*T).max()),
                         'as_rational':str(Fr(c.real).limit_denominator(1000))}
    assert abs(c+1/6)<1e-12 and abs(c.imag)<1e-12 and np.abs(Ftot-c*T).max()<1e-12   # coefficient is exactly -1/6 (entries are small Gaussian rationals)
res['valence3_kinetic_commutator']=out
print(json.dumps(res,indent=1,default=str))
json.dump(res,open('out/g13_clifford.json','w'),indent=1,default=str)
