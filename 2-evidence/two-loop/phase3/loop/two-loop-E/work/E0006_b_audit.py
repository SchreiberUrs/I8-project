"""Independent D=11 b-ghost audit through first nonminimal degree.
CK 1212.5175v2 (2.30)-(2.31); Karlsson 1412.5983v3 (4.4a).
No Track C or prior Track E modules are used. Fractions are exact.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache, reduce
from itertools import combinations, permutations, product
from math import prod
from operator import matmul
import json
import numpy as np

# Interleaved split-Clifford basis on five binary spin indices.
I2=np.eye(2,dtype=int)
X=np.array([[0,1],[1,0]])
Y=np.array([[0,-1],[1,0]])
Z=np.diag([1,-1])
AX=tuple(range(11))
SP=tuple(range(32))
S=(1,-1)*5+(1,)
E=np.eye(32,dtype=int)
GG=tuple(reduce(np.kron,[Z]*j+[a]+[I2]*(4-j)) for j in range(5) for a in (X,Y))+(reduce(np.kron,[Z]*5),)
C=reduce(matmul,[GG[i] for i in (1,3,5,7,9)])
PAIRS=tuple(combinations(AX,2))
TRIPS=tuple(combinations(AX,3))

@lru_cache(None)
def alternator(indices):
    if len(set(indices))!=len(indices): return 0,tuple(sorted(indices))
    return (-1)**sum(x>y for i,x in enumerate(indices) for y in indices[i+1:]),tuple(sorted(indices))

@lru_cache(None)
def blade(indices):
    return reduce(matmul,(GG[i] for i in indices),E)

def form(indices):
    sign,indices=alternator(tuple(indices))
    return sign*blade(indices) if sign else np.zeros_like(E)

def rvec(v):
    return np.asarray(v,dtype=object)

def rational(arr,n,d=1):
    return rvec(arr)*F(n,d)

def contraction(v,m,w):
    return v@(m@w)

def pairform(v,w,grade):
    return {k:int(contraction(v,C@blade(k),w)) for k in combinations(AX,grade)}

def dot_eta(m,n):
    return 2*sum(m[i,j]*n[i,j]*S[i]*S[j] for i,j in PAIRS)

def lower(m):
    return {ij:v*prod(S[i] for i in ij) for ij,v in m.items()}

def pmatrix(p):
    return sum((int(p[i])*GG[i] for i in AX if p[i]),np.zeros_like(E))

def five_value(table,k):
    s,b=alternator(k)
    return s*table[b] if s else 0

def L_terms(m,r):
    # Return twice the printed L1, with all ordered spacetime indices.
    md=lower(m);rd=lower(r)
    out=[]
    for (a,b),(c,d) in product(PAIRS,repeat=2):
        z=md[a,b]*rd[c,d]-rd[a,b]*md[c,d]
        if z:
            out.extend([(a,b,c,d,z),(b,a,c,d,-z),(a,b,d,c,-z),(b,a,d,c,z)])
    return out

def ck_b1(lam,L,five,p,eta):
    # Numerator K is 7 times the five-form bracket times 2 L1.
    kraw=defaultdict(int)
    for a,b,c,d,z in L:
        for i,j in permutations(AX,2):
            sign,t=alternator((i,j,d))
            if sign: kraw[t]+=7*z*S[d]*sign*five_value(five,(a,b,c,i,j))
        if b==d:
            for t in TRIPS: kraw[t]+=12*z*S[b]*five_value(five,(a,c)+t)
    DD=np.zeros((32,32),dtype=object)
    current=np.zeros(32,dtype=object)
    for (i,j,k),h in kraw.items():
        if not h: continue
        DD+=h*S[i]*S[j]*S[k]*rvec(blade((i,j,k))@C)
        # N_[ij p_k] = (N_ij p_k+N_jk p_i+N_ki p_j)/3.
        for a,b,c in ((i,j,k),(j,k,i),(k,i,j)):
            current+=h*S[a]*S[b]*p[c]*(form((a,b))@lam)
    return rational(DD,-1,12*14*eta**2),rational(current,2,3*14*eta**2)

def karlsson_b1(lam,L,five,p,eta):
    DD=np.zeros((32,32),dtype=object)
    n6=np.zeros(32,dtype=object)
    for a,b,c,d,z in L:
        DD-=z*np.outer(GG[a]@lam,form((b,c,d))@lam)
        for i,j in permutations(AX,2):
            fab=five_value(five,(a,b,c,i,j))
            if fab:
                n6+=6*z*fab*S[i]*p[j]*(form((d,i))@lam)
            # The two summed indices of N_ij are both ordered.
            coeff=fab*S[d]*p[d]
            if b==d:
                coeff-=S[b]*sum(p[h]*five_value(five,(a,h,c,i,j)) for h in AX if p[h])
            if coeff:
                n6+=2*z*coeff*S[i]*S[j]*(form((i,j))@lam)
    return rational(DD,1,2*eta**2),rational(n6,1,3*2*eta**2)

def make(lam,bar,rho,p,operator):
    # Full p_a, {D_i,D_j}=-2(C Gamma^a)_ij p_a, q=lambda^i D_i.
    M=pairform(lam,lam,2); B=pairform(bar,bar,2); P=pairform(bar,rho,2)
    eta=dot_eta(M,B)
    assert eta and all(int(lam@C@g@lam)==int(bar@C@g@bar)==int(bar@C@g@rho)==0 for g in GG)
    gp=pmatrix(p)
    g=-2*C@gp
    def Bslash(biv): return sum((s*blade(ij) for ij,s in lower(biv).items()),np.zeros_like(E))
    O=-gp@Bslash(B)
    # The symplectic index convention for the lower-index D is
    # (lambda Gamma^ab Gamma^i D) = -D^T Gamma^i Gamma^ab lambda.
    # (D Gamma_ijk D) = D^T Gamma_ijk C D; N_ij lambda = Gamma_ij lambda.
    # The full ab sum cancels CK's 1/2 in b0.
    V=rational(O@lam,1,eta)
    sV=(rational(-2*gp@Bslash(P)@lam,1,eta)-V*F(2*dot_eta(M,P),eta))
    L=L_terms(B,P)
    A,u=(ck_b1 if operator=='CK' else karlsson_b1)(lam,L,pairform(lam,lam,5),p,eta)
    # Do not assume u tangent when taking this ambient jet; verify it.
    assert not any(contraction(lam,C@a,u) for a in GG)
    d_eta=4*sum(contraction(lam,C@blade(ij),u)*x for ij,x in lower(B).items())
    uV=(O@u-V*d_eta)*F(1,eta)
    # Only the skew DD tensor contributes to a commutator; the raw
    # unsymmetrized DD product is independently used on test fields below.
    skew=(A-A.T)*F(1,2)
    q0=contraction(lam,g,V)
    norm=sum(S[i]*int(p[i])**2 for i in AX)
    q1=sV+2*skew@g@lam+u
    Wcl=2*skew@g@V
    W=Wcl+uV
    return dict(lam=lam,bar=bar,rho=rho,p=p,eta=eta,L=L,V=V,A=A,u=u,g=g,sV=sV,
        uV=uV,q0=q0,norm=norm,q1=q1,Wcl=Wcl,W=W,dd_scalar=(A*g).sum()*F(1,2))

def fixture():
    l=rvec(E[0]+2*E[21])
    b=C@l
    # All these are Spin tangent directions, independently of the other spinor.
    r=(form((0,3))+2*form((4,9))-form((1,8)))@b
    p=np.array([1,0,2,0,-1,0,0,1,0,0,1])
    return l,b,r,rvec(p)

def sparse(x):
    return {str(i):str(v) for i,v in enumerate(x) if v}

# Direct exterior-polynomial superspace. No Clifford commutator formula is
# used inside this evaluator. Keep r=epsilon*rho on the far left.
def plus(*terms):
    out=defaultdict(F)
    for a,f in terms:
        if a:
            for mask,c in f.items(): out[mask]+=a*c
    return {m:v for m,v in out.items() if v}

def trunc(f,h):
    return {m:v for m,v in f.items() if m.bit_count()<=h}

def entries(v):
    return [(i,c) for i,c in enumerate(v) if c]

def d_apply(v,f,g,cap):
    dv=entries(v)
    wedge=entries((g@v)*F(1,2))
    out=defaultdict(F)
    for mask,c in f.items():
        deg=mask.bit_count()
        if deg-1<=cap:
            for i,a in dv:
                bit=1<<i
                if mask&bit: out[mask^bit]+=(-1)**((mask&(bit-1)).bit_count())*a*c
        if deg+1<=cap:
            for i,a in wedge:
                bit=1<<i
                if not mask&bit: out[mask|bit]+=(-1)**((mask&(bit-1)).bit_count())*a*c
    return {m:x for m,x in out.items() if x}

def dd_apply(A,f,g,cap):
    # Use the raw coefficients, including both orders of every D_i D_j.
    out=[]
    for j in SP:
        if any(A[:,j]):
            dj=d_apply(E[j],f,g,cap+1)
            if dj: out.append((1,d_apply(A[:,j],dj,g,cap)))
    return plus(*out)

def word(z,letters,cap=1,initial=None):
    # Jets are (coefficient at r0, coefficient of epsilon, unbarred
    # directional derivative of r0, barred directional derivative of r0).
    l=z['lam']; g=z['g']
    f={1<<7:F(1),(1<<3)|(1<<5)|(1<<9):F(1)}
    scale=int(l[0])**3
    v0=plus((scale,f));v1={}
    du=plus((3*int(l[0])**2*z['u'][0],f));ds={}
    if initial is not None: v0,v1,du,ds=initial
    for pos in range(len(letters)-1,-1,-1):
        letter=letters[pos]
        h=cap+sum(2 if c=='b' else 1 for c in letters[:pos])
        if letter=='q':
            x=l; xu=z['u']; xs=np.zeros(32,dtype=object)
            y1=plus((1,trunc(ds,h)),(-1,d_apply(x,v1,g,h)))
        elif letter=='b':
            x=z['V'];xu=z['uV'];xs=z['sV']
            y1=plus((1,dd_apply(z['A'],v0,g,h)),(1,trunc(du,h)),(-1,d_apply(x,v1,g,h)))
        else: raise ValueError(letter)
        yu=plus((1,d_apply(xu,v0,g,h)),(1,d_apply(x,du,g,h)))
        ys=plus((1,d_apply(xs,v0,g,h)),(1,d_apply(x,ds,g,h)))
        v0,v1,du,ds=d_apply(x,v0,g,h),y1,yu,ys
    return trunc(v0,cap),trunc(v1,cap)

def operator_test(z):
    l=z['lam'];g=z['g'];V=z['V'];W=z['W'];n=z['norm']
    assert z['q0']==n and not any(z['q1']) and not contraction(V,g,V)
    assert not contraction(l,g,W) and any(W)
    assert any(contraction(l,C@gamma,W) for gamma in GG)
    f=word(z,'')[0]
    qb,bq=word(z,'qb'),word(z,'bq')
    assert plus((1,qb[0]),(1,bq[0]))==plus((n,f))
    assert not plus((1,qb[1]),(1,bq[1]))
    bb=word(z,'bb')
    raw_wave={(1<<7):1,(1<<3)|(1<<5)|(1<<9):1}
    reduced=d_apply(W,plus((int(l[0])**3,raw_wave)),g,1)
    assert not bb[0] and bb[1]==reduced and bb[1].get(0)
    q3,threeq=word(z,'qbbb'),word(z,'bbbq')
    assert not plus((1,q3[0]),(1,threeq[0]))
    cubic=plus((1,q3[1]),(1,threeq[1]))
    assert cubic==plus((n,bb[1]))
    kernel=word(z,'bbb')
    assert not kernel[0] and kernel[1]==plus((-1,d_apply(V,d_apply(W,raw_wave,g,2),g,1)))
    # (g lambda).V is the denominator of the pointwise primitive with x=V.
    assert contraction(l,g,V)==n
    # The even primitive H=(W.D V.D - V.D W.D)/(2n) for r W.D.
    # With epsilon on the left, [epsilon H,q]_+ = epsilon[H,q].
    # [H,q]=W.D when n!=0; here is a direct exterior check.
    prim_result=None
    if n:
        H=(np.outer(W,V)-np.outer(V,W))*F(1,2*n)
        lhs=plus((1,dd_apply(H,d_apply(l,raw_wave,g,3),g,1)),
                 (-1,d_apply(l,dd_apply(H,raw_wave,g,2),g,1)))
        assert lhs==bb[1]
        prim_result=str(lhs[0])
    return dict(box=str(n),eta=str(z['eta']),W=sparse(W),clifford_piece=sparse(z['Wcl']),
         coefficient_derivative=sparse(z['uV']),q0_theta7=str(plus((1,qb[0]),(1,bq[0])).get(1<<7,0)),
         q1_two_orders_theta0=[str(qb[1].get(0,0)),str(bq[1].get(0,0))],
         b_square_theta0=str(bb[1][0]),graded_bb_theta0=str(2*bb[1][0]),
         Qb_cubed_theta0=str(cubic.get(0,0)),pointwise_denominator=str(contraction(l,g,V)),
         pointwise_primitive_bracket=prim_result,normal_vector=sparse([contraction(l,C@gamma,W) for gamma in GG]),
         q_closed=str(contraction(l,g,W)),dd_scalar=str(z['dd_scalar']))

def exterior3(a,b,c):
    out=defaultdict(F)
    for (i,x),(j,y),(k,z) in product(entries(a),entries(b),entries(c)):
        sign,slots=alternator((i,j,k))
        if sign: out[sum(1<<s for s in slots)]+=sign*x*y*z
    return {m:v for m,v in out.items() if v}

def physical_threeform(z):
    # C_{abc} transverse and p wedge C != 0. The leading physical wave
    # is -1/8 Y^a Y^b Y^c C_abc, Y^a=lambda C Gamma^a theta.
    p,l,g=z['p'],z['lam'],z['g']
    assert z['norm']==0
    for inds in combinations((i for i in AX if not p[i]),3):
        y=[l@C@GG[i] for i in inds];dy=[z['u']@C@GG[i] for i in inds]
        phi=plus((F(-3,4),exterior3(*y)))
        jets=[]
        for j in range(3):
            args=y.copy();args[j]=dy[j]
            jets.append((F(-3,4),exterior3(*args)))
        # The full reduced operator has one D. Higher components of the
        # physical wave cannot feed its theta^2 coefficient.
        result=d_apply(z['W'],phi,g,2)
        if not result: continue
        initial=(phi,{},plus(*jets),{})
        nested=word(z,'bb',2,initial)
        assert not nested[0] and nested[1]==result
        assert all(i not in inds for i in AX if p[i]) and any(p)
        mask=min(result)
        return dict(three_form_indices=inds,theta_slots=[i for i in SP if mask>>i&1],
            nonzero_theta2=len(result),b_square=str(result[mask]),graded_square=str(2*result[mask]))
    raise AssertionError('No transverse three-form coefficient found.')

def check_clifford():
    assert np.array_equal(C.T,-C) and np.array_equal(C@C,-E)
    for i,j in product(AX,repeat=2):
        assert np.array_equal(GG[i]@GG[j]+GG[j]@GG[i],(2*S[i] if i==j else 0)*E)
        assert np.array_equal((C@GG[i]).T,C@GG[i])
    # C times complex conjugation commutes with every Euclidean even
    # Clifford generator, after each negative axis is multiplied by i.
    for i,j in PAIRS:
        gij=blade((i,j));conjugation=(-1)**sum(S[t]<0 for t in (i,j))
        assert np.array_equal(C@gij*conjugation,gij@C)

def jet_control(z):
    # Coefficients of eta and eta V on a straight ambient secant. Only its
    # first derivative is used; both directions satisfy the tangent equations.
    l=z['lam'];b=z['bar'];u=z['u'];r=z['rho'];gp=pmatrix(z['p'])
    def eta_num(x,y):
        m={ij:contraction(x,C@blade(ij),x) for ij in PAIRS}
        barr={ij:contraction(y,C@blade(ij),y) for ij in PAIRS}
        slash=sum((v*blade(ij) for ij,v in lower(barr).items()),np.zeros((32,32),dtype=object))
        return dot_eta(m,barr),-gp@slash@x
    for x,y,expected in [(u,np.zeros(32,dtype=object),z['uV']),
                         (np.zeros(32,dtype=object),r,z['sV'])]:
        up,un=eta_num(l+x,b+y);down,dn=eta_num(l-x,b-y)
        dh=(up-down)*F(1,2);dnum=(un-dn)*F(1,2)
        assert not any(dnum-z['V']*dh-z['eta']*expected)

def main():
    check_clifford()
    l,b,r,p=fixture()
    null=rvec([3,0,4,2,0,5,2,1,1,0,0])
    report={}
    for tag in ('CK','Karlsson'):
        off=make(l,b,r,p,tag);on=make(l,b,r,null,tag)
        report[tag]=dict(off_shell=operator_test(off),null=operator_test(on),
                         transverse_three_form=physical_threeform(on))
        assert off['W'][7]==F(-1,16) and on['W'][7]==F(1,16)
        jet_control(off)
        radial=make(l,b,b,p,tag)
        assert not radial['L'] and not any(radial['q1']) and not any(radial['W'])
        scaled=make(l,b,-r,3*p,tag)
        assert not any(scaled['W']+9*off['W'])
        # Another independent barred fibre above the same projective plane.
        b2=rvec(E[31]+3*E[10])
        r2=(form((0,3))+2*form((4,9))-form((1,8)))@b2
        other=make(l,b2,r2,p,tag)
        assert other['eta']==-192 and not any(other['q1']) and other['W'][7]==F(-1,16)
    assert report['CK']['off_shell']['W']==report['Karlsson']['off_shell']['W']
    assert report['CK']['null']['W']==report['Karlsson']['null']['W']
    assert report['CK']['transverse_three_form']==report['Karlsson']['transverse_three_form']
    print(json.dumps(dict(arithmetic="Q; integral Clifford blades are signed permutations",
        compact_frame=dict(lambda_spinor=sparse(l),bar=sparse(b),rho=sparse(r),signature=S,
                           off_momentum=list(map(int,p)),null_momentum=list(map(int,null))),
        controls=["all 121 Clifford brackets","compact real structure","tangent unbarred jets",
                  "finite barred and unbarred numerator secants","radial r null",
                  "momentum and form rescalings","second barred fibre eta=-192"],
        wave="lambda[0]^3 (theta[7]+theta[3]theta[5]theta[9]) exp(p.x)",results=report),indent=2))

if __name__=='__main__':
    main()
