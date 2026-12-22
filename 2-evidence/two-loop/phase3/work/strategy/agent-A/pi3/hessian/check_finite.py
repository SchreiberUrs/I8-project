"""Independent finite-background determinant checks, including non-pure spinors.

Evaluate undifferentiated component formulae at finite matrices; for a rational
direction recover its derivative independently by a first lift modulo p**2.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations,permutations
from math import factorial
from time import process_time
import numpy as np
from cjs_aux import AX,B,DUAL,G,I32,PAIRS,TRIPLES,check_stop,sign,word,write_result
from fibre_determinant import Fiber,null_columns,pauli,set3,singlet
from fractions import Fraction as F

def detmod(a,mod,p):
    """Unit-pivot elimination on an invertible reduction over F_p."""
    a=a.copy()%mod
    det=1
    for j in range(len(a)):
        hit=np.flatnonzero(a[j:,j]%p)
        if not len(hit): raise ValueError(("singular reduction",j,p))
        i=j+int(hit[0])
        if i!=j:
            a[[i,j]]=a[[j,i]]
            det=-det
        coeff=int(a[j,j])
        det=det*coeff%mod
        ix=j+1+np.flatnonzero(a[j+1:,j])
        if len(ix):
            f=(a[ix,j]*pow(coeff,-1,mod))%mod
            a[ix,j:]=(a[ix,j:]-f[:,None]*a[j,j:])%mod
    return det%mod

def parity_order(t):
    return sign(sum(x>y for i,x in enumerate(t) for y in t[i+1:]))

def spin_E(w):
    """Independent (3.21) with all ranks 1,2,5; in 55296*E units."""
    bare=w@B
    terms={}
    for r in (1,2,5):
        slots=defaultdict(lambda: np.zeros_like(I32))
        for ix in combinations(AX,r):
            coeff=int(bare@word(tuple(DUAL[i] for i in ix))@w)
            if not coeff: continue
            for k in range(min(r,2)+1):
                for pre in permutations(ix,k):
                    rest=tuple(i for i in ix if i not in pre)
                    slots[pre]+=coeff*parity_order(pre+rest)*factorial(len(rest))*word(rest)
        terms[r]=slots
    a,b,c=[terms[r] for r in (1,2,5)]
    e=np.zeros((352,352),dtype=np.int64)
    for m in AX:
        for n in AX:
            i,j=DUAL[m],DUAL[n]
            g=int(i==n)
            e1=24*(-60*(a[i,]@G[n]+G[m]@a[j,])+216*g*a[()]+29*G[m]@a[()]@G[n])
            e2=12*(504*b[i,j]-36*g*b[()]+48*G[m]@b[j,]-48*b[i,]@G[n]+7*G[m]@b[()]@G[n])
            e5=(-144*c[i,j]-12*c[i,]@G[n]-12*G[m]@c[j,]+G[m]@c[()]@G[n])
            e[32*m:32*(m+1),32*n:32*(n+1)]=(e1+e2+e5)@B
    assert np.array_equal(e,e.T)
    return e

def at(fiber,e,einv,det_e,A,w,Emat,mod):
    """The actual constraint Jacobians, with retained c=c2=0; hol c does not enter."""
    red=(lambda a: a%mod) if mod else (lambda a: a)
    if not mod and det_e!=1: raise ValueError("integer path requires det(e)=1")
    c=np.zeros_like(fiber.c)
    bare=w@B
    beta1=np.array([bare@G[DUAL[a]] for a in AX])
    vec=red(einv.T@beta1)
    for k,(a,b) in enumerate(PAIRS):
        c[:121,k].reshape(11,11)[:,a]+=e[:,DUAL[b]]
        c[:121,k].reshape(11,11)[:,b]-=e[:,DUAL[a]]
        c[286:,k]=word((a,b))@w
    for m in AX:
        sl=slice(55+32*m,55+32*(m+1))
        c[11*m:11*(m+1),sl]=beta1
        c[286:,sl]=-int(vec[m]@w)*I32
    omega={}
    for i,j in PAIRS:
        v=np.zeros(32,dtype=np.int64)
        for a in np.flatnonzero(e[i]):
            for b in np.flatnonzero(e[j]):
                v=red(v+red(int(e[i,a])*int(e[j,b]))*(bare@word((a,b))))
        omega[i,j]=v
    g=vec.copy()
    g=np.vstack((g,*[red(omega[i,j]+A[:,i,j]@vec) for i,j in PAIRS]))
    for l,indices in enumerate(TRIPLES):
        for k,m in enumerate(indices):
            cs=indices[:k]+indices[k+1:]
            c[121+l,55+32*m:55+32*(m+1)]=-sign(k)*omega[cs]
    g=red(g[np.ix_(fiber.v,fiber.u)])
    c=red(red(fiber.y.T@red(c))@fiber.x)
    eH=red(np.kron(e.T,I32)@fiber.h)
    sq=red(red(eH.T@red(Emat))@eH)
    if mod: sq=sq*pow(int(det_e),-1,mod)%mod
    return c,g,sq

def total_squared(dets,mod):
    a,b,c=dets
    return (a*a * pow(b,-2,mod)*pow(c,-1,mod))%mod

def direction(fiber,v,p,base,E0):
    mod=p*p
    f,A,wa=singlet(v)
    e=(np.eye(11,dtype=np.int64)+p*f)%mod
    inv=(np.eye(11,dtype=np.int64)-p*f)%mod
    d=(1+p*int(np.trace(f)))%mod
    w=np.zeros(32,dtype=np.int64);w[0]=1+p*wa
    # E is quadratic in the spinor. No derivative from the separate program is used.
    coeff=(1+p*wa)**2%mod
    mats=at(fiber,e,inv,d,p*A,w,(E0*coeff)%mod,mod)
    val=[detmod(m,mod,p) for m in mats]
    J2=total_squared(val,mod)*pow(base,-1,mod)%mod
    assert (J2-1)%p==0
    return ((J2-1)//p * pow(2,-1,p))%p

def main():
    tick=process_time();check_stop()
    f=Fiber()
    e=np.eye(11,dtype=np.int64)
    A=np.zeros((11,11,11),dtype=np.int64)
    q=np.zeros(32,dtype=np.int64);q[0]=1
    E0=spin_E(q)
    assert np.array_equal(E0,f.e)
    singlets=[[1,1,5,1,0],[0,2,0,0,1]]
    targets=[F(23115,43),F(929795,1806)]
    data={"independent_scalar_checks":{},"finite_form_checks":[]}
    for p in (101,1009,1013):
        mod=p*p
        base=total_squared([detmod(m,mod,p) for m in f.blocks],mod)
        read=[direction(f,v,p,base,E0) for v in singlets]
        assert read==[(s.numerator*pow(s.denominator,-1,p))%p for s in targets]
        data["independent_scalar_checks"][p]=read
    # Two unrelated polarized holomorphic ghost-for-ghost backgrounds.
    # Constraints (3.16),(3.18) solve linearly for eta in spin degree three.
    # A nonsimple form checks directions for which the residual vector bracket is nonzero.
    for masks in ((7,), (7,25), (7,14,21)):
        w=q.copy()
        for j,m in enumerate(masks): w[m]=j+1
        E1=spin_E(w)
        p=1009
        m,n,t=at(f,e,e,1,A,w,E1,p)
        ref=[detmod(x,p,p) for x in f.blocks]
        ratios=[detmod(x,p,p)*pow(i,-1,p)%p for x,i in zip((m,n,t),ref)]
        vb=np.array([w@B@G[DUAL[i]]@w for i in AX])
        form=np.array([w@B@word(z)@w for z in PAIRS if z[0]>=5 and z[1]<10])
        assert not np.any(vb[:5]) and not vb[10] and np.any(form)
        assert ratios==[1,1,1]
        data["finite_form_checks"].append(dict(masks=masks,individual_determinant_ratios=ratios,
                 nonzero_residual_vector_entries=int(np.count_nonzero(vb[5:10])),
                 changed_open_matrix=bool(np.any((t-f.blocks[2])%p))))
    # A genuine residual K_psi source. Its mixed even u,H Hessian can change although
    # the determinant of the constrained Gaussian is independent of that block.
    u=q*0;u[7]=1
    cross=(spin_E(q+u)-spin_E(q-u))//2
    assert not np.any((spin_E(q+u)-spin_E(q-u))%2)
    outside=np.vstack((f.c[:,55:],f.e))
    residual=np.array(null_columns(outside),dtype=np.int64).T
    reads=f.h.T@cross@residual
    hits=np.argwhere(reads)
    data["source_control"]={"residual_Kpsi_basis_dimension":residual.shape[1],"nonzero_cross_entries":len(hits)}
    if len(hits):
        i,j=map(int,hits[0])
        data["source_control"].update(first_cross_entry=int(reads[i,j]),basis_number=j,aux_basis_number=i,
                  source_components=[[int(k)//32,int(k)%32,int(residual[k,j])] for k in np.flatnonzero(residual[:,j])])
    # Check that the selected transverse C wave has no induced free SUSY/ghost forcing.
    flux=(0,1,7,8); up=lambda s:tuple(DUAL[i] for i in s)
    for mu in AX:
        term=24*word(up(flux)+(mu,))[:,0]
        for j,a in enumerate(flux):
            if mu==a:term=term-48*sign(j)*word(up(flux[:j]+flux[j+1:]))[:,0]
        assert not np.any(term)
    for a,b in PAIRS:
        assert not (q@B@word(up((a,b)+flux))@q)
    data["flat_Q_wave_flux_forcing_zero"]=True
    data["cpu_seconds"]=process_time()-tick
    write_result("independent-checks.json",data)
    print(data)

if __name__=="__main__":
    main()
