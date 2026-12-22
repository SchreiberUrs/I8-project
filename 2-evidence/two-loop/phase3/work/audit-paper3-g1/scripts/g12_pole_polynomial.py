"""G1.2 (part 1): exact polynomial checks for the two-loop d^12 R^4 pole coordinates.
Audit script, independent of track-B code.  Uses sympy rationals only."""
import sympy as sp, json, hashlib, sys
s,t=sp.symbols('s t'); u=-s-t
sig2=sp.expand(s**2+t**2+u**2); sig3=sp.expand(s*t*u)
B=sp.expand(sig2**3); D=sp.expand(sig3**2)
p6=sp.expand(s**6+t**6+u**6)
res={}
# Newton identity claimed: s^6+t^6+u^6 = B/4 + 3D
res['newton_p6']= sp.simplify(p6-(B/4+3*D))==0
pole=sp.expand(438*p6-53*s**2*t**2*u**2)
res['pole_equals_219/2B+1261D']= sp.expand(pole-(sp.Rational(219,2)*B+1261*D))==0
# uniqueness of coordinates: B,D independent
a,b=sp.symbols('a b'); sol=sp.solve(sp.Poly(sp.expand(pole-(a*B+b*D)),s,t).coeffs(),[a,b])
res['coords']=str(sol)
# alternative t0=1/16 convention: (219/32,1261/16)
res['t0_1/16']=str((sp.Rational(219,2)/16, sp.Rational(1261,16)))
# B-0001 linear algebra on its table (metric rows, form rows) in (B,D) coords
X=( (sp.Rational(-21,4),-1470),(0,-525)); Y=((-1113,19446),(0,6930)); Z=((105,-1890),(0,-2625))
def comb(cx,cy,cz):
    return tuple(tuple(sp.nsimplify(cx*X[k][i]+cy*Y[k][i]+cz*Z[k][i]) for i in range(2)) for k in range(2))
L=comb(66,5,0); M=comb(-5,0,1)
res['L']=str(L); res['M']=str(M)
res['L_form_zero']= L[1]==(0,0); res['M_form_zero']= M[1]==(0,0)
det=L[0][0]*M[0][1]-L[0][1]*M[0][0]; res['det']=str(det)
res['det_claim_-64608705/2']= det==sp.Rational(-64608705,2)
bB=tuple(sp.nsimplify((-104*L[0][i]+4*M[0][i])/615321) for i in range(2))
bD=tuple(sp.nsimplify(sp.Rational(5,1230642)*L[0][i]+sp.Rational(563,3076605)*M[0][i]) for i in range(2))
res['bottom_B']=str(bB); res['bottom_D']=str(bD)
res['bottoms_ok']= bB==(1,0) and bD==(0,1)
# pole prefactor numerics: 48*5791500
res['48*5791500']=48*5791500
res['5791500_factor']=str(sp.factorint(5791500))
print(json.dumps(res,indent=1)); json.dump(res,open('out/g12_pole_polynomial.json','w'),indent=1)
assert all(v for k,v in res.items() if isinstance(v,bool))
