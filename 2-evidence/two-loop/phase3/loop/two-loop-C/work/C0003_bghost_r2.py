"""C3.3(iv') (track C): search for the r^2 part of the CK b-ghost by the {Q,b} = box identity (exploratory).

Complete covariant spans (A's frame, upper indices, all contraction-count patterns): r^1 two-D (52 patterns: M, P, two
D-forms (l g^(k) D), k <= 5), r^1 N-d (7: M, P, (l g^(5) l) or (l g^(2) l), N^ij or N, k), r^2 D-N (787: M, P, P,
lambda-bilinear, D-form, N).  Joint exact linear algebra (mod a 20-bit prime) of the r^1 and r^2 parts of {Q,b} = box at
four generic points (Spin(11) sampler), then verification of the found solution at further generic points.
Outcome recorded in C0003-bghost-r2.json: the antisymmetric two-D and scalar parts of the r^2 identity are solved
(and verified at new points); the N-part is not (fails at new points) -> b2 is not found in this span.
"""
import os as _os, sys, itertools, json, numpy as np, time
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import C0003_superfields as SF, C0002_kernels as K
from flint import nmod_mat
G=SF.G; C=SF.C; ETA=SF.ETA; AX=range(11); P=SF.PRIMES[int(_os.environ.get('CPRIME','0'))]
inv=lambda x: pow(int(x)%P,P-2,P)
t0=time.time()
LET='abcdefghijklmnopqrstuvwABCDEFGHIJKLMNOPQRSTUVW'
def bil2(x,y):
    M=np.zeros((11,11),dtype=np.int64)
    for a,b in itertools.combinations(AX,2):
        v=-int(x.dot(C).dot(G[a]).dot(G[b]).dot(y)); M[a,b]=v; M[b,a]=-v
    return M%P
def formvecs(lam,k):
    if k==0: return lam%P
    out=np.zeros((11,)*k+(32,),dtype=np.int64)
    for idx in itertools.combinations(AX,k):
        v=SF.LU(idx).T.dot(lam)%P
        for p in itertools.permutations(range(k)):
            out[tuple(idx[q] for q in p)]=SF.psign(list(p))*v%P
    return out
def bilin(lam,k):
    out=np.zeros((11,)*k,dtype=np.int64)
    for idx in itertools.combinations(AX,k):
        x=int(lam.dot(SF.LL(idx)).dot(lam))
        for p in itertools.permutations(range(k)):
            out[tuple(idx[q] for q in p)]=SF.psign(list(p))*x
    return out%P
def count_patterns(sizes, forbid_pairs=()):
    """symmetric contraction-count matrices with zero diagonal and given row sums; forbid_pairs: index pairs (i,j) not allowed."""
    n=len(sizes); pairs=[(i,j) for i in range(n) for j in range(i+1,n) if (i,j) not in forbid_pairs]
    res=[]
    def rec(idx,rem,cur):
        if idx==len(pairs):
            if all(r==0 for r in rem): res.append(dict(cur))
            return
        i,j=pairs[idx]
        for c in range(0,min(rem[i],rem[j])+1):
            rem[i]-=c; rem[j]-=c; cur[(i,j)]=c
            rec(idx+1,rem,cur)
            rem[i]+=c; rem[j]+=c
        cur.pop((i,j),None)
    rec(0,list(sizes),{})
    return res
def contract(objs, pattern, free_axes, maxsize=4e7):
    """objs: list of (array, nidx); axes beyond nidx are free (spinor) axes kept in the output in the order of free_axes.
    All vector indices upper; each contraction lowers one side with ETA.  Greedy pairwise contraction mod P."""
    letters=iter(LET)
    specs=[[None]*o[1] for o in objs]
    pos=[0]*len(objs)
    lowered=[]
    for (i,j),c in sorted(pattern.items()):
        for _ in range(c):
            L=next(letters)
            specs[i][pos[i]]=L; specs[j][pos[j]]=L
            lowered.append((j,pos[j])); pos[i]+=1; pos[j]+=1
    arrs=[]; full=[]; fl=[]
    for oi,(a,nidx) in enumerate(objs):
        a2=a
        for (j,pj) in lowered:
            if j==oi:
                sh=[1]*a.ndim; sh[pj]=11
                a2=(a2*ETA.reshape(sh))%P
        arrs.append(a2)
        extra=''.join(next(letters) for _ in range(a.ndim-nidx))
        fl.append(extra); full.append(''.join(specs[oi])+extra)
    out=''.join(fl[i] for i in free_axes)
    items=list(zip(arrs,full))
    while len(items)>1:
        best=None
        for i in range(len(items)):
            for j in range(i+1,len(items)):
                si,sj=items[i][1],items[j][1]
                others=''.join(items[t][1] for t in range(len(items)) if t not in (i,j))
                keep=''.join(dict.fromkeys(ch for ch in si+sj if ch in out or ch in others))
                size=11**sum(1 for ch in keep if ch not in ''.join(fl))*32**sum(1 for ch in keep if ch in ''.join(fl))
                shared=sum(1 for ch in si if ch in sj)
                if best is None or size<best[0] or (size==best[0] and shared>best[3]):
                    best=(size,i,j,shared,keep)
        size,i,j,shared,keep=best
        if size>maxsize: return None
        (ai,si),(aj,sj)=items[i],items[j]
        r=np.einsum(si+','+sj+'->'+keep,ai,aj)%P
        items=[items[t] for t in range(len(items)) if t not in (i,j)]+[(r,keep)]
    a,sp=items[0]
    if sp!=out: a=np.einsum(sp+'->'+out,a)%P
    return a

P=int(_os.environ.get('P20','1048573'))
inv=lambda x: pow(int(x)%P,P-2,P)
class Pt:
    def __init__(s_,seed):
        rng=np.random.default_rng(seed)
        s_.lam=lam=SF.randpure(rng); lb=SF.randpure(rng)
        rb=K.r_basis(lb); s_.sl=[sum(int(rng.integers(-3,4))*v for v in rb) for _ in range(2)]
        s_.k=k=rng.integers(-3,4,11)%P
        Ll=bil2(lam,lam)%P; M=bil2(lb,lb)%P; s_.Pu=[bil2(lb,s)%P for s in s_.sl]; s_.Mu=M
        E2=np.outer(ETA,ETA)
        s_.eta=int(np.sum(Ll*M*E2)%P)
        s_.ok=s_.eta!=0
        if not s_.ok: return
        s_.ie=inv(s_.eta); s_.phi=[int(np.sum(Ll*p*E2)%P) for p in s_.Pu]
        s_.F={kk:formvecs(lam,kk)%P for kk in range(0,6)}
        s_.B={5:bilin(lam,5),2:Ll}
        s_.w=s_.F[2]; s_.lamv=lam%P
        lC=lam.dot(C)%P
        ke=np.zeros(32,dtype=np.int64)
        for e in AX: ke=(ke+int(k[e])*(lC.dot(G[e])%P))%P
        s_.ke=ke; s_.kup=(ETA*k)%P
def b0_s(p, slot):
    E2=np.outer(ETA,ETA)
    Ml=(p.Mu*E2)%P; Pl=(p.Pu[slot]*E2)%P
    i=p.ie; d=2*p.phi[slot]%P
    sM=(-i*i%P*d%P*Ml + 2*i*Pl)%P
    V=np.zeros(32,dtype=np.int64)
    for a,b in itertools.permutations(AX,2):
        if sM[a,b]==0: continue
        for j in AX:
            if p.k[j]==0: continue
            u=G[j].dot(G[a]).dot(G[b]).dot(p.lam)%P
            V=(V+int(sM[a,b])*int(p.k[j])%P*u)%P
    return V*inv(2)%P
# pattern lists
R1_2D=[]
for k1 in range(0,6):
    for k2 in range(0,6):
        if (4+k1+k2)%2: continue
        for pat in count_patterns([2,2,k1,k2]): R1_2D.append((k1,k2,pat))
R1_N=[]
for bdeg in (5,2):
    for nd in (2,0):
        if (4+bdeg+nd+1)%2: continue
        for pat in count_patterns([2,2,bdeg,nd,1]): R1_N.append((bdeg,nd,pat))
R2_DN=[]
for bdeg in (5,2):
    for kd in range(0,6):
        for nd in (2,0):
            if (6+bdeg+kd+nd)%2: continue
            for pat in count_patterns([2,2,2,bdeg,kd,nd]): R2_DN.append((bdeg,kd,nd,pat))
print('patterns r1 2D',len(R1_2D),'r1 N',len(R1_N),'r2 DN',len(R2_DN),flush=True)
def objs_r1_2D(p,Mx,Px,k1,k2):
    return [(Mx,2),(Px,2),(p.F[k1],k1),(p.F[k2],k2)]
def r1_ops(p,Mx,Px):
    """returns list of (A or None, Nv or None) for all r^1 patterns, for coefficient built from (Mx, Px)."""
    out=[]
    for k1,k2,pat in R1_2D:
        A=contract(objs_r1_2D(p,Mx,Px,k1,k2),pat,[2,3])
        out.append(('2D',A))
    for bdeg,nd,pat in R1_N:
        Nobj=(p.w,2) if nd==2 else (p.lamv,0)
        Nv=contract([(Mx,2),(Px,2),(p.B[bdeg],bdeg),Nobj,(p.kup,1)],pat,[3])
        out.append(('N',Nv))
    return out
def r2_ops(p,Mx,P1,P2):
    out=[]
    for bdeg,kd,nd,pat in R2_DN:
        Nobj=(p.w,2) if nd==2 else (p.lamv,0)
        R=contract([(Mx,2),(P1,2),(P2,2),(p.B[bdeg],bdeg),(p.F[kd],kd),Nobj],pat,[4,5])
        out.append(R)
    return out

def run(seeds=(1,3,4)):
    cols_names=None; rows=[]
    for seed in seeds:
        p=Pt(seed)
        if not p.ok: continue
        ie=p.ie; i2=ie*ie%P; i3=i2*ie%P
        tA=time.time()
        o_M0=r1_ops(p,p.Mu,p.Pu[0]); o_M1=r1_ops(p,p.Mu,p.Pu[1])
        o_01=r1_ops(p,p.Pu[0],p.Pu[1]); o_10=r1_ops(p,p.Pu[1],p.Pu[0])
        r2a=r2_ops(p,p.Mu,p.Pu[0],p.Pu[1]); r2b=r2_ops(p,p.Mu,p.Pu[1],p.Pu[0])
        print('ops built',seed,round(time.time()-tA,1),flush=True)
        n1=len(o_M0); n2=len(r2a)
        if cols_names is None:
            cols_names=['b0']+['r1_%d'%i for i in range(n1)]+['r2_%d'%i for i in range(n2)]
        # r^1 rows
        v0=b0_s(p,0)
        r1vecs=[]
        for kind,X in o_M0:
            if X is None: r1vecs.append(np.zeros(32,dtype=np.int64)); continue
            if kind=='2D': v=(X.T.dot(p.ke)-X.dot(p.ke))%P
            else: v=X%P
            r1vecs.append(v*i2%P)
        for xi in range(32):
            row=[int(v0[xi])]+[int(v[xi]) for v in r1vecs]+[0]*n2
            if any(row): rows.append(row)
        # r^2: {s, r1 op}
        mats=[np.zeros((32,32),dtype=np.int64)]; nvs=[np.zeros(32,dtype=np.int64)]
        f0=(-4*i3%P*p.phi[0])%P; f1=(-4*i3%P*p.phi[1])%P; g=2*i2%P
        for t in range(n1):
            kind=o_M0[t][0]
            Xs=[o_M1[t][1],o_01[t][1],o_M0[t][1],o_10[t][1]]
            if any(X is None for X in Xs):
                mats.append(np.zeros((32,32),dtype=np.int64)); nvs.append(np.zeros(32,dtype=np.int64)); continue
            # [f(s=0) op(M,P1) + g op(P0,P1)] - [f(s=1) op(M,P0) + g op(P1,P0)]
            Y=(f0*Xs[0]+g*Xs[1]-f1*Xs[2]-g*Xs[3])%P
            if kind=='2D': mats.append(Y); nvs.append(np.zeros(32,dtype=np.int64))
            else: mats.append(np.zeros((32,32),dtype=np.int64)); nvs.append(Y)
        for t in range(n2):
            if r2a[t] is None or r2b[t] is None:
                mats.append(np.zeros((32,32),dtype=np.int64)); nvs.append(np.zeros(32,dtype=np.int64)); continue
            R=(r2a[t]-r2b[t])*i3%P
            mats.append(R); nvs.append((-p.ke.dot(R))%P)
        iu=np.triu_indices(32,1)
        anti=[(m-m.T)%P for m in mats]
        for (a_,b_) in zip(*iu):
            row=[int(m[a_,b_]) for m in anti]
            if any(row): rows.append(row)
        CGk=sum(int(p.k[e])*(C.dot(G[e])%P) for e in AX)%P
        row=[int(np.sum(((m+m.T)%P)*CGk)%P) for m in mats]
        if any(row): rows.append(row)
        for xi in range(32):
            row=[int(v[xi]) for v in nvs]
            if any(row): rows.append(row)
        print('point',seed,'rows',len(rows),round(time.time()-t0,1),flush=True)
    A=nmod_mat(rows,P); R,rk=A.rref()
    piv=[]
    for i in range(rk):
        for j in range(len(cols_names)):
            if int(R[i,j]): piv.append(j); break
    free=[j for j in range(len(cols_names)) if j not in piv]
    print('columns',len(cols_names),'rank',rk,'b0 pivot',0 in piv)
    sols=[]
    for f in free:
        vec=[0]*len(cols_names); vec[f]=1
        for i,pj in enumerate(piv): vec[pj]=(-int(R[i,f]))%P
        if vec[0]: sols.append(vec)
    print('solutions with b0 != 0:',len(sols))
    return cols_names,sols,R,piv


def op_r1(p,i,Mx,Px):
    if i<len(R1_2D):
        k1,k2,pat=R1_2D[i]; return '2D',contract(objs_r1_2D(p,Mx,Px,k1,k2),pat,[2,3])
    b,nd,pat=R1_N[i-len(R1_2D)]
    Nobj=(p.w,2) if nd==2 else (p.lamv,0)
    return 'N',contract([(Mx,2),(Px,2),(p.B[b],b),Nobj,(p.kup,1)],pat,[3])


def op_r2(p,i,Mx,P1,P2):
    b,kd,nd,pat=R2_DN[i]; Nobj=(p.w,2) if nd==2 else (p.lamv,0)
    return contract([(Mx,2),(P1,2),(P2,2),(p.B[b],b),(p.F[kd],kd),Nobj],pat,[4,5])


def verify(names, sol, seeds):
    res=[]
    for seed in seeds:
        p=Pt(seed)
        if not p.ok:
            continue
        ie=p.ie; i2=ie*ie%P; i3=i2*ie%P
        v=sol[0]*b0_s(p,0)%P
        A=np.zeros((32,32),dtype=np.int64); Nv=np.zeros(32,dtype=np.int64)
        f0=(-4*i3%P*p.phi[0])%P; f1=(-4*i3%P*p.phi[1])%P; g=2*i2%P
        for j,c in sol.items():
            n=names[j]
            if n.startswith('r1_'):
                i=int(n[3:])
                kind,X=op_r1(p,i,p.Mu,p.Pu[0])
                vv=(X.T.dot(p.ke)-X.dot(p.ke))%P if kind=='2D' else X%P
                v=(v+c*vv%P*i2)%P
                X1=op_r1(p,i,p.Mu,p.Pu[1])[1]; X01=op_r1(p,i,p.Pu[0],p.Pu[1])[1]; X10=op_r1(p,i,p.Pu[1],p.Pu[0])[1]
                Y=(f0*X1+g*X01-f1*X-g*X10)%P
                if kind=='2D': A=(A+c*Y)%P
                else: Nv=(Nv+c*Y)%P
            elif n.startswith('r2_'):
                i=int(n[3:])
                Rr=(op_r2(p,i,p.Mu,p.Pu[0],p.Pu[1])-op_r2(p,i,p.Mu,p.Pu[1],p.Pu[0]))*i3%P
                A=(A+c*Rr)%P; Nv=(Nv-c*p.ke.dot(Rr))%P
        CGk=sum(int(p.k[e])*(C.dot(G[e])%P) for e in AX)%P
        res.append(dict(seed=seed, r1_zero=not np.any(v), r2_antisym_zero=not np.any((A-A.T)%P),
                        r2_scalar_zero=int(np.sum(((A+A.T)%P)*CGk)%P)==0, r2_N_zero=not np.any(Nv)))
        print(res[-1],flush=True)
    return res


def describe(names, j):
    n=names[j]
    if n=='b0': return 'b0'
    i=int(n[3:])
    if n.startswith('r1_'):
        if i<len(R1_2D):
            k1,k2,pat=R1_2D[i]; return 'r1 two-D k1=%d k2=%d counts %s'%(k1,k2,{str(a):b for a,b in pat.items() if b})
        b,nd,pat=R1_N[i-len(R1_2D)]; return 'r1 N-d bil%d N%d counts %s'%(b,nd,{str(a):c for a,c in pat.items() if c})
    b,kd,nd,pat=R2_DN[i]; return 'r2 D-N bil%d D%d N%d counts %s'%(b,kd,nd,{str(a):c for a,c in pat.items() if c})


def rat(x):
    for d in range(1,2000):
        u=x*d%P
        if u<2000: return '%d/%d'%(u,d) if d>1 else str(u)
        if P-u<2000: return '-%d/%d'%(P-u,d) if d>1 else '-%d'%(P-u)
    return '?'


if __name__=='__main__':
    names,sols,R,piv=run(seeds=(1,2,3,4))
    out=dict(prime=P, patterns=dict(r1_twoD=len(R1_2D), r1_Nd=len(R1_N), r2_DN=len(R2_DN)), fit_points=[1,2,3,4],
             solutions_with_b0=len(sols))
    if sols:
        v=sols[0]; iv=inv(v[0]); sol={j:(v[j]*iv%P) for j in range(len(names)) if v[j]}
        out['first_solution']={describe(names,j):rat(c) for j,c in sol.items()}
        out['verification_new_points']=verify(names, sol, (5,6,8,9,10,11))
    json.dump(out,open('C0003-bghost-r2.json','w'),indent=1)
    print(json.dumps(out,indent=1))
