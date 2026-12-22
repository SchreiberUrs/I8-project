"""G1.2 (part 2): independent recomputation of the four-point projections of quartic
full-superspace bottoms X, Y, Z (REPORT-B-0001, table 'Covariant bottom').
Method (auditor's own code): for each leg build the 84 physical 3-form polarizations on the
screen of a null momentum in a Lorentzian 3-plane, x = p ^ eps (4-form).  Build the pair
bilinears b_ij, T_ij,ab (de Donder-traced stress tensor) and U_ij = x_i ^ x_j.  Form the
Bose-symmetric bottoms X, Y, Z and the four-form part of stu*M_tree split as metric exchange
sum_ch (prod of other two Mandelstams) * S_ch and form exchange sum_ch (..) * (U,U)_ch.
Pair them by the complete orthonormal physical state sum.  Fit each pairing to a*B + b*D,
B=(s^2+t^2+u^2)^3, D=(stu)^2, using several kinematic quartets (one used only as a check).
Floating point (float64) with relative-accuracy reporting; exact certificate is separate."""
import numpy as np, itertools, json, sys, time
dim=11
eta=np.array([-1.]+[1.]*10)
def subsets(k): return list(itertools.combinations(range(dim),k))
S3,S4,S8=subsets(3),subsets(4),subsets(8)
i3={I:n for n,I in enumerate(S3)}; i4={I:n for n,I in enumerate(S4)}; i8={I:n for n,I in enumerate(S8)}
def perm_sign(seq):
    seq=list(seq); s=1
    for i in range(len(seq)):
        for j in range(i+1,len(seq)):
            if seq[i]>seq[j]: s=-s
    return s
etaI4=np.array([np.prod(eta[list(I)]) for I in S4])
etaI3=np.array([np.prod(eta[list(I)]) for I in S3])
etaI8=np.array([np.prod(eta[list(I)]) for I in S8])
# wedge 1-form ^ 3-form -> 4-form : matrix acting on (p, eps)
def wedge13(p,e3):
    x=np.zeros(len(S4))
    for J,c in e3.items():
        for a in range(dim):
            if a in J or p[a]==0: continue
            seq=(a,)+J; I=tuple(sorted(seq)); x[i4[I]]+=perm_sign(seq)*p[a]*c
    return x
# iota_a : 4-form -> 3-form  (iota_a x)_J = x_{aJ}
Jmats=[]
for a in range(dim):
    M=np.zeros((len(S3),len(S4)))
    for J in S3:
        if a in J: continue
        seq=(a,)+J; I=tuple(sorted(seq)); M[i3[J],i4[I]]=perm_sign(seq)
    Jmats.append(M)
# wedge 4^4 -> 8 : for each K, matrix W_K with U_K = x^T W_K y
Wlist=[]
for K in S8:
    rows=[];cols=[];vals=[]
    for I in itertools.combinations(K,4):
        Jc=tuple(sorted(set(K)-set(I))); sg=perm_sign(I+Jc)
        rows.append(i4[I]); cols.append(i4[Jc]); vals.append(sg)
    Wlist.append((np.array(rows),np.array(cols),np.array(vals,float)))
def leg_states(pu):
    """pu: contravariant momentum (E,a,b) in plane axes 0,1,2.  Returns X (330x84), weights."""
    E,a,b=pu
    p=np.zeros(dim); p[0]=-E; p[1]=a; p[2]=b      # lower index
    n=np.zeros(dim); n[1]=-b; n[2]=a                # lower index of ntilde=(0,-b,a); n.n=E^2
    tr=list(range(3,11)); cols=[]; w=[]
    for T in itertools.combinations(tr,3):
        cols.append(wedge13(p,{T:1.0})); w.append(1.0)
    for P2 in itertools.combinations(tr,2):
        # eps = ntilde ^ e_i ^ e_j  (components on axes 1,2 for ntilde)
        e3={}
        for ax in (1,2):
            if n[ax]==0: continue
            seq=(ax,)+P2; e3[tuple(sorted(seq))]=e3.get(tuple(sorted(seq)),0)+perm_sign(seq)*n[ax]
        cols.append(wedge13(p,e3)); w.append(1.0/(E*E))
    return np.array(cols).T, np.array(w)
def pair_families(Xi,Xj):
    b=Xi.T@(etaI4[:,None]*Xj)
    IX=[ (Jmats[a]@Xi) for a in range(dim)]; IY=[(Jmats[a]@Xj) for a in range(dim)]
    T=np.zeros((dim,dim,Xi.shape[1],Xj.shape[1]))
    for a in range(dim):
        for c in range(dim):
            T[a,c]=IX[a].T@(etaI3[:,None]*IY[c])
    T=T+T.transpose(1,0,2,3)
    for a in range(dim): T[a,a]-=eta[a]*b      # eta_ab lower = eta
    U=np.zeros((len(S8),Xi.shape[1],Xj.shape[1]))
    for k,(r,c,v) in enumerate(Wlist):
        U[k]=Xi[r].T@(v[:,None]*Xj[c])
    trT=np.einsum('a,aamn->mn',eta,T)
    return b,T,U,trT
def type_tensor(kind,fam1,fam2):
    """returns 4-index tensor [n_i,n_j,n_k,n_l] (flattened 2D (ij),(kl)) for bottom of given kind"""
    b1,T1,U1,t1=fam1; b2,T2,U2,t2=fam2; N=b1.shape[0]
    if kind=='X':
        return np.outer(b1.ravel(),b2.ravel())
    if kind=='Y':
        A1=(T1*(eta[:,None,None,None]*eta[None,:,None,None])).reshape(dim*dim,-1)
        A2=T2.reshape(dim*dim,-1)
        return A1.T@A2 - np.outer(t1.ravel(),t2.ravel())/9.0
    if kind=='Z':
        A1=(U1*etaI8[:,None,None]).reshape(len(S8),-1); A2=U2.reshape(len(S8),-1)
        return A1.T@A2
pairings=[((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]
def canon(tens,pr,N):
    """reshape tensor indexed [(i,j),(k,l)] to canonical [n0,n1,n2,n3]"""
    (i,j),(k,l)=pr
    t=tens.reshape(N,N,N,N)
    order=[i,j,k,l]; inv=[order.index(m) for m in range(4)]
    return t.transpose(inv)
def run(quartet):
    t0=time.time()
    legs=[leg_states(p) for p in quartet]
    N=84
    W=[w for _,w in legs]
    wt=np.einsum('a,b,c,d->abcd',*W)
    fams={}
    for pr in pairings:
        for (i,j) in pr:
            fams[(i,j)]=pair_families(legs[i][0],legs[j][0])
    # Mandelstams (mostly plus): s_ij = -(p_i+p_j)^2 ; use contravariant plane comps
    def msq(v): return -v[0]**2+v[1]**2+v[2]**2
    P=[np.array(q,float) for q in quartet]
    s=-msq(P[0]+P[1]); t=-msq(P[0]+P[2]); u=-msq(P[0]+P[3])
    chw={pairings[0]:t*u, pairings[1]:s*u, pairings[2]:s*t}
    Kten={}
    for kind in ('Y','Z'):
        acc=np.zeros((N,N,N,N))
        for pr in pairings:
            acc+=chw[pr]*canon(type_tensor(kind,fams[pr[0]],fams[pr[1]]),pr,N)
        Kten[kind]=acc*wt
    out={}
    for kind in ('X','Y','Z'):
        acc=np.zeros((N,N,N,N))
        for pr in pairings:
            acc+=canon(type_tensor(kind,fams[pr[0]],fams[pr[1]]),pr,N)
        out[kind]={'metric':float(np.sum(acc*Kten['Y'])),'form':float(np.sum(acc*Kten['Z']))}
        del acc
    B=(s*s+t*t+u*u)**3; D=(s*t*u)**2
    return dict(s=s,t=t,u=u,B=B,D=D,vals=out,sec=time.time()-t0)
if __name__=='__main__':
    quartets=[ [(5,3,4),(5,-3,-4),(-5,-5,0),(-5,5,0)],
               [(5,3,4),(5,-3,-4),(-5,-4,-3),(-5,4,3)],
               [(5,3,4),(5,-3,-4),(-5,0,-5),(-5,0,5)],
               [(5,3,4),(5,-3,-4),(-5,3,-4),(-5,-3,4)] ]
    res=[run(q) for q in quartets]
    json.dump(res,open(sys.argv[1] if len(sys.argv)>1 else 'out/g12_superspace_raw.json','w'),indent=1)
    for r in res: print(r['s'],r['t'],r['u'],r['sec'],r['vals'])
