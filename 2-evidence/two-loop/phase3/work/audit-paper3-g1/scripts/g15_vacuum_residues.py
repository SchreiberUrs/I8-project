"""G1.5: independent checks of Route U's scalar integration stage.
(1) R_D(a,b,c)=prod Gamma(D/2-x)/(2 Gamma(D/2) prod Gamma(x)) : check that the 2-simplex Schwinger integral
    int_simplex prod a_x^{x-1} U^{-D/2} = prod Gamma(D/2-x)/Gamma(D/2)  (convergent cases, mpmath quadrature),
    the triangle IBP rule on the closed form (all ordered triples, odd D=3..31), the ten D=11 table entries,
    and the dimension-shift identity of Theorem 'strict Schwinger' (sec 5.5) as a bonus.
(2) The published two-loop D=11 four-point pole (Bern et al. hep-th/9802162 eq. 4.3) from the planar and
    non-planar double boxes: Symanzik polynomials by spanning-tree / 2-forest enumeration (auditor's code),
    chain Dirichlet integration, closed form in D=19.  Exact rationals times pi."""
import itertools, json, math, sys
from fractions import Fraction as Fr
import sympy as sp, mpmath as mp
def gamma_half_over_sqrtpi(x2):
    """Gamma(x)/sqrt(pi) for x=x2/2 half-integer (x2 odd), as Fraction"""
    assert x2%2==1
    if x2>0:
        m=(x2-1)//2; return Fr(math.factorial(2*m),4**m*math.factorial(m))
    m=(1-x2)//2; return Fr((-4)**m*math.factorial(m),math.factorial(2*m))
def R(D,a,b,c):
    """closed form coefficient of 1/eps, in units of pi (odd D, integer indices a+b+c=D)"""
    num=Fr(1)
    for x in (a,b,c): num*=gamma_half_over_sqrtpi(D-2*x)
    num/=gamma_half_over_sqrtpi(D)
    den=2*math.factorial(a-1)*math.factorial(b-1)*math.factorial(c-1)
    return num/den          # times pi^{3/2}/pi^{1/2}=pi
res={}
# --- ten unordered D=11 entries vs A-0004 table
table={(1,1,9):Fr(1,362880),(1,2,8):Fr(-1,45360),(1,3,7):Fr(1,12960),(1,4,6):Fr(-1,6480),(1,5,5):Fr(1,5184),
       (2,2,7):Fr(1,9072),(2,3,6):Fr(-1,5040),(2,4,5):Fr(1,9072),(3,3,5):Fr(1,10080),(3,4,4):Fr(1,22680)}
parts=[t for t in itertools.combinations_with_replacement(range(1,10),3) if sum(t)==11]
res['number_of_unordered_triples_D11']=len(parts)
res['table_matches']=all(R(11,*t)==table[t] for t in parts) and set(parts)==set(table)
# --- numerical check of the simplex integral (convergent cases: all x < D/2)
mp.mp.dps=30
def simplex_num(D,a,b,c):
    f=lambda u,v: (u**(a-1))*(((1-u)*v)**(b-1))*(((1-u)*(1-v))**(c-1))*(1-u)*(u*(1-u)*v+(1-u)*v*(1-u)*(1-v)+(1-u)*(1-v)*u)**(-mp.mpf(D)/2)
    return mp.quad(f,[0,1],[0,1])
num_checks=[]
for (D,t) in [(11,(3,4,4)),(11,(2,4,5)),(11,(3,3,5)),(11,(1,5,5)),(13,(4,4,5)),(15,(5,5,5)),(19,(6,6,7)),(9,(3,3,3))]:
    closed=float(R(D,*t)*2*math.factorial(t[0]-1)*math.factorial(t[1]-1)*math.factorial(t[2]-1))*math.pi   # prod Gamma(D/2-x)/Gamma(D/2)
    n=float(simplex_num(D,*t))
    num_checks.append({'D':D,'idx':t,'closed':closed,'numeric':n,'rel_err':abs(n-closed)/abs(closed)})
res['simplex_integral_numeric']=num_checks
# --- IBP on the closed form (lines: k^2 index a, l^2 index b, (k-l)^2 index c), leading pole order d->D, R(..0..)=0:
#  d/dk.k     : (D-2a-c) R(a,b,c) = c [R(a-1,b,c+1) - R(a,b-1,c+1)]
#  d/dk.(k-l) : (D-a-2c) R(a,b,c) = a [R(a+1,b,c-1) - R(a+1,b-1,c)]
def Rz(D,a,b,c): return Fr(0) if min(a,b,c)<=0 else R(D,a,b,c)
nibp=0; ok=True
for D in range(3,33,2):
    for a in range(1,D-1):
        for b in range(1,D-a):
            c=D-a-b
            if c<1: continue
            ok&= (D-2*a-c)*Rz(D,a,b,c)==c*(Rz(D,a-1,b,c+1)-Rz(D,a,b-1,c+1))
            ok&= (D-a-2*c)*Rz(D,a,b,c)==a*(Rz(D,a+1,b,c-1)-Rz(D,a+1,b-1,c))
            nibp+=2
res['IBP_relations_checked']=nibp; res['IBP_all_ok']=ok
# --- dimension shift identity (sec 5.5 item 3): a+b+c=D+1:  b R_{D+2}(a,b+1,c)+c R_{D+2}(a,b,c+1) = (2/D) R_D(a-1,b,c)
nds=0; ok=True
for D in range(3,33,2):
    for a in range(1,D+1):
        for b in range(1,D+1-a):
            c=D+1-a-b
            if c<1: continue
            lhs=b*Rz(D+2,a,b+1,c)+c*Rz(D+2,a,b,c+1); rhs=Fr(2,D)*Rz(D,a-1,b,c)
            ok&=(lhs==rhs); nds+=1
res['dimension_shift_checked']=nds; res['dimension_shift_all_ok']=ok
res['marked_444_D11 (k_perp^2/k^2 on (3,4,4)): -2/11*R(3,4,4)']=str(Fr(-2,11)*R(11,3,4,4))
# --- (2) double boxes
s,t=sp.symbols('s t'); u=-s-t
def mand(legs):
    legs=frozenset(legs)
    if len(legs) in (0,1,3,4): return 0
    if legs in (frozenset({1,2}),frozenset({3,4})): return s
    if legs in (frozenset({2,3}),frozenset({1,4})): return t
    return u
def symanzik(edges,legs_at,nv):
    E=len(edges); al=sp.symbols('a0:%d'%E)
    def comps(sub):
        par=list(range(nv))
        def f(x):
            while par[x]!=x: par[x]=par[par[x]]; x=par[x]
            return x
        for e in sub:
            x,y=edges[e]; rx,ry=f(x),f(y)
            if rx==ry: return None
            par[rx]=ry
        cs={}
        for v in range(nv): cs.setdefault(f(v),[]).append(v)
        return list(cs.values())
    U=0;Fp=0
    for sub in itertools.combinations(range(E),nv-1):
        if comps(sub) is not None: U+=sp.Mul(*[al[e] for e in range(E) if e not in sub])
    for sub in itertools.combinations(range(E),nv-2):
        cs=comps(sub)
        if cs is None or len(cs)!=2: continue
        legs=[l for v in cs[0] for l in legs_at.get(v,[])]
        m=mand(legs)
        if m!=0: Fp+=sp.Mul(*[al[e] for e in range(E) if e not in sub])*m
    return al,sp.expand(U),sp.expand(Fp)
# planar: vertices 0..3 carry legs 1..4, 4,5 trivalent internal
planar_edges=[(4,1),(1,0),(0,5),(4,2),(2,3),(3,5),(4,5)]
planar_chains=[[0,1,2],[3,4,5],[6]]
planar_legs={0:[1],1:[2],2:[3],3:[4]}
# nonplanar: chain1 4-1-0-5 (legs 2,1), chain2 4-2-5 (leg 3), chain3 4-3-5 (leg 4)
np_edges=[(4,1),(1,0),(0,5),(4,2),(2,5),(4,3),(3,5)]
np_chains=[[0,1,2],[3,4],[5,6]]
np_legs={0:[1],1:[2],2:[3],3:[4]}
def pole_poly(edges,chains,legs):
    al,U,Fp=symanzik(edges,legs,6)
    A,B,C=[sum(al[e] for e in ch) for ch in chains]
    assert sp.expand(U-(A*B+B*C+C*A))==0
    F4=sp.Poly(sp.expand(Fp**4),*al)
    tot=0
    for mon,coef in F4.terms():
        xs=[];w=Fr(1)
        for ch in chains:
            n=[mon[e] for e in ch]; N=sum(n); m=len(ch)
            for k in n: w*=math.factorial(k)
            w/=math.factorial(N+m-1); xs.append(N+m)
        assert sum(xs)==19
        # int A^{x-1}B^{y-1}C^{z-1} U^{-19/2} = prod Gamma(19/2-x)/Gamma(19/2) = 2*R_19*prod Gamma(x)
        val=R(19,*xs)*2*math.factorial(xs[0]-1)*math.factorial(xs[1]-1)*math.factorial(xs[2]-1)
        tot+=sp.Rational(w.numerator,w.denominator)*sp.Rational(val.numerator,val.denominator)*coef
    return sp.expand(tot), len(F4.terms()), Fp
IP,nP,FP=pole_poly(planar_edges,planar_chains,planar_legs)
INP,nNP,FNP=pole_poly(np_edges,np_chains,np_legs)
res['F_planar_terms']=len(sp.Add.make_args(sp.expand(FP.subs(s,1).subs(t,1)) if False else FP)); res['F_nonplanar_terms']=len(sp.Add.make_args(FNP))
res['F4_monomials_planar']=nP; res['F4_monomials_nonplanar']=nNP
def swap(expr,a,b):
    x=sp.Symbol('x_'); return sp.expand(expr.subs(a,x).subs(b,sp.Symbol('y_')).subs(x,b).subs(sp.Symbol('y_'),a))
# channel functions: I(s,t) given as polynomial in s,t (u=-s-t). Build I(X,Y) for Mandelstam args
S_,T_=sp.symbols('S_ T_')
def as_fun(expr): return sp.Lambda((S_,T_),expr.subs({s:S_,t:T_},simultaneous=True))
fP=as_fun(IP); fNP=as_fun(INP)
tot=0
for (X,Y,Z) in [(s,t,u),(t,u,s),(u,s,t)]:
    tot+=X**2*(fP(X,Y)+fP(X,Z)+fNP(X,Y)+fNP(X,Z))
tot=sp.expand(tot)
target=sp.expand((438*(s**6+t**6+u**6)-53*s**2*t**2*u**2)/5791500)
ratio=sp.simplify(tot/target)
res['sum_channels_over_target (should be +-1, units pi)']=str(ratio)
res['planar_pole_poly_units_pi']=str(sp.factor(IP))
json.dump(res,open('out/g15_vacuum_residues.json','w'),indent=1,default=str)
print(json.dumps(res,indent=1,default=str))
