"""G1.3: independent exact recomputation of the one-loop pentagon cut of REPORT-A-0003 / NOTE-A-0003-2:
five on-shell three-forms, closed physical gravitino loop with five ordinary CJS Pauli vertices,
gravitino state sum (T^{ab}-H^aH^b/9) kslash.  Real 32-dim irreducible rep of Cl(6,5) (signs as in A-0003),
exact integer arithmetic (python-flint fmpz_mat).  Auditor's own construction; only the fixture data
(momenta, blades, initial cut momentum, metric signs, vertex structure) are taken from A-0003."""
import numpy as np, itertools, json, sys
import flint
dim=11
etad=np.array([1,1,1,1,1,-1,-1,-1,-1,-1,1])           # axes 0..10
s1=np.array([[0,1],[1,0]]); s3=np.array([[1,0],[0,-1]]); ep=np.array([[0,1],[-1,0]]); I2=np.eye(2,dtype=int)
def kron(*ms):
    out=np.array([[1]])
    for m in ms: out=np.kron(out,m)
    return out
A=[kron(*([s3]*k),s1,*([I2]*(4-k))) for k in range(5)]   # square +1
B=[kron(*([s3]*k),ep,*([I2]*(4-k))) for k in range(5)]   # square -1
Om=np.eye(32,dtype=int)
for k in range(5): Om=Om@A[k]@B[k]
plus_axes=[0,1,2,3,4,10]; minus_axes=[5,6,7,8,9]
def build(sign):
    Gm=[None]*11
    for k,ax in enumerate([0,1,2,3,4]): Gm[ax]=sign*A[k]
    for k,ax in enumerate(minus_axes): Gm[ax]=sign*B[k]
    Gm[10]=sign*Om
    for a in range(11):
        for b in range(11):
            assert (Gm[a]@Gm[b]+Gm[b]@Gm[a]==2*(a==b)*etad[a]*np.eye(32,dtype=int)).all()
    vol=np.eye(32,dtype=int)
    for g in Gm: vol=vol@g
    return Gm,vol
def perm_sign(seq):
    s=1; seq=list(seq)
    for i in range(len(seq)):
        for j in range(i+1,len(seq)):
            if seq[i]>seq[j]: s=-s
    return s
def run(sign,qrefs,reverse=False):
    Gm,vol=build(sign)
    volsc=int(vol[0,0]); assert (vol==volsc*np.eye(32,dtype=int)).all()
    def gprod(idx):
        out=np.eye(32,dtype=int)
        for i in idx: out=out@Gm[i]
        return out
    def slash(k):   # k contravariant -> k_a Gamma^a = sum eta_aa k^a Gamma^a
        return sum(int(etad[a]*k[a])*Gm[a] for a in range(11) if k[a]!=0)
    def vec(plane,comp=None):
        v=np.zeros(11,dtype=int)
        for ax,c in zip((0,1,5,6),plane): v[ax]=c
        if comp:
            for ax,c in comp.items(): v[ax]+=c
        return v
    P=[2*vec(x) for x in [(-4,0,0,-4),(5,0,-3,4),(2,0,0,-2),(0,1,0,1),(-3,-1,3,1)]]
    blades=[(2,8,9),(4,8,9),(2,4,10),(2,7,8),(3,4,9)]
    l1=vec((-1,-5,3,-1),{2:3,7:5})
    dot=lambda a,b:int(sum(etad*a*b))
    ells=[l1]
    for p in P[:-1]: ells.append(ells[-1]+p)
    assert all(dot(p,p)==0 for p in P) and all(dot(l,l)==0 for l in ells) and (sum(P)==0).all()
    assert all((ells[(i+1)%5]-ells[i]==P[i]).all() for i in range(5))
    # field strengths F = p ^ eps with p lowered (covariant components), as dict over sorted 4-tuples
    def Fform(p,bl):
        pl=etad*p; F={}
        for a in range(11):
            if pl[a]==0 or a in bl: continue
            seq=(a,)+bl; F[tuple(sorted(seq))]=F.get(tuple(sorted(seq)),0)+perm_sign(seq)*int(pl[a])
        return F
    Fs=[Fform(P[i],blades[i]) for i in range(5)]
    def vertex(F):   # K^{mu nu} = Gamma^{mu nu abcd}F_abcd + 12 Gamma^{ab} F_ab^{mu nu}; 352x352 integer
        K=np.zeros((11,11,32,32),dtype=np.int64)
        for I,c in F.items():
            for mu in range(11):
                for nu in range(11):
                    if mu==nu: continue
                    if mu not in I and nu not in I:
                        K[mu,nu]+=24*c*gprod((mu,nu)+I)          # 24 orderings of abcd
                    if mu in I and nu in I:
                        rest=[x for x in I if x not in (mu,nu)]
                        # F_{ab mu nu} with (a,b) ordered: sum_{a!=b} Gamma^{ab}F_{ab}^{mu nu} = 2 Gamma^{a<b} F_{a b mu nu} * eta^mu mu eta^nu nu
                        a,b=rest; sgn=perm_sign((a,b,mu,nu))
                        K[mu,nu]+=12*2*c*sgn*int(etad[mu]*etad[nu])*gprod((a,b))
        return K.transpose(0,2,1,3).reshape(352,352)
    def statesum_lower(k,q):   # returns (integer matrix M, denominator) with N_{nu rho}=M/den
        d=dot(k,q); assert d!=0
        ks=slash(k); qs=slash(q)
        H=[ d*Gm[a]-(k[a]*qs+q[a]*ks) for a in range(11)]      # d*H^a
        N=np.zeros((11,11,32,32),dtype=object)
        for a in range(11):
            for b in range(11):
                T=d*(a==b)*etad[a]-(k[a]*q[b]+q[a]*k[b])          # d*T^{ab} (eta^{ab}=eta_aa delta)
                blk=9*d*T*ks - (H[a]@H[b])@ks                     # 9 d^2 (T - HH/9) kslash
                N[a,b]=int(etad[a]*etad[b])*blk.astype(object)   # lower both indices
        M=N.transpose(0,2,1,3).reshape(352,352)
        return M,9*d*d
    def fz(M): return flint.fmpz_mat([[int(x) for x in row] for row in M])
    Ks=[fz(vertex(F)) for F in Fs]
    Ns=[]; den=1
    for i in range(5):
        M,dd=statesum_lower(ells[i],qrefs[i]); Ns.append(fz(M)); den*=dd
        # rank of the state-sum numerator (expected 128)
    ranks=[np.linalg.matrix_rank(np.array(statesum_lower(ells[i],qrefs[i])[0],dtype=float)) for i in range(5)]
    # loop: vertex i sits between ell_i (in) and ell_{i+1} (out); word K_i N(ell_{i+1}) ... closing
    W=flint.fmpz_mat(352,352)
    W=Ks[0]*Ns[1]*Ks[1]*Ns[2]*Ks[2]*Ns[3]*Ks[3]*Ns[4]*Ks[4]*Ns[0]
    tr=sum(int(W[i,i]) for i in range(352))
    from fractions import Fraction
    return Fraction(tr,den),volsc,ranks
if __name__=='__main__':
    def v(plane): 
        x=np.zeros(11,dtype=int)
        for ax,c in zip((0,1,5,6),plane): x[ax]=c
        return x
    cands=[(1,0,1,0),(1,0,-1,0),(1,0,0,1),(1,0,0,-1),(0,1,1,0),(0,1,-1,0),(0,1,0,1),(0,1,0,-1)]
    etad_=np.array([1,1,1,1,1,-1,-1,-1,-1,-1,1])
    def ells_():
        P=[2*v(x) for x in [(-4,0,0,-4),(5,0,-3,4),(2,0,0,-2),(0,1,0,1),(-3,-1,3,1)]]
        l=v((-1,-5,3,-1)); l[2]+=3; l[7]+=5; L=[l]
        for p in P[:-1]: L.append(L[-1]+p)
        return L
    L=ells_()
    def pick(skip):
        out=[]
        for l in L:
            good=[c for c in cands if int(sum(etad_*l*v(c)))!=0]
            out.append(v(good[skip]))
        return out
    qA=pick(0); qB=pick(1)   # two independent sets of in-plane null references
    out={}
    for label,qs in (('refA',qA),('refB',qB)):
        for sign in (1,-1):
            val,volsc,ranks=run(sign,qs)
            out['%s_irrep_sign%+d'%(label,sign)]={'trace':str(val),'volume_scalar':volsc,'statesum_ranks':[int(r) for r in ranks]}
            print(label,sign,val,volsc,ranks,flush=True)
    json.dump(out,open('out/g13_pentagon.json','w'),indent=1)
