"""Complete 13-edge ordinary normal period on an actual screened 10C tester.
Short RS currents and normal rotation are differentiated before any kinetic cancellation.
"""
from A0012_actual_cs import *
from A0012_fp_chain import projective,rising,comb,factorial
from flint import fmpz_mpoly_ctx
from collections import defaultdict
from math import lcm
def tracepoly(row,o,a,path):
    ring=fmpz_mpoly_ctx.get(('x0','x1','x2','x3','rad'));xx=ring.gens();zero=ring.constant(0)
    H,J,fac=vertices(row,o,a);X=tuple(xx[i]+R[i]*xx[4] for i in range(4))+(xx[4],)
    k=(0,)*5;M={};U=opR().tocoo()
    for i,j,v in zip(U.row,U.col,U.data):
        if v:M.setdefault(int(i),{})[int(j)]=ring.constant(int(v))
    for label in path:
        D={};new={}
        for h,A in enumerate(J[label]):
            z=X[h]+k[h];co=A.tocoo()
            for i,j,c in zip(co.row,co.col,co.data):
                if j in M and c:
                    ij=(int(i),int(j));D[ij]=D.get(ij,zero)+int(c)*z
        for (i,j),t in D.items():
            out=new.setdefault(i,{})
            for b,v in M[j].items():out[b]=out.get(b,zero)+t*v
        M={i:{b:v for b,v in out.items() if v} for i,out in new.items()}
        k=add(k,H[label])
    pol=sum((u.get(i,zero) for i,u in M.items()),zero)
    for q in ((2,-1,3,5,2),(-1,4,2,-1,3)):
        coords=tuple(q[i]-q[4]*R[i] for i in range(4))+(q[4],)
        assert int(pol(*coords))==evaluate(row,o,a,path,q,True)
    return pol,fac,ring
def geometry(path,ring):
    H,V,P=chart();states=[(0,)*5]
    for i in path:
        w=tuple(H[i][z]-H[i][4]*R[z] for z in range(4))+(H[i][4],)
        states.append(add(states[-1],w))
    xx=ring.gens();v=ray();d=lcm(*(w.denominator for w in v))
    g=2*xx[-1]*(sum((int(d*v[i])*xx[i] for i in range(4)),d*xx[-1]))
    return states,g,d
def moments(states,g,d):
    vv=[tuple(s)+(int(g(*s)),) for s in states if any(s)]
    @cache
    def hh(i,x):
        if not i:return int(not any(x))
        v=vv[i-1];return hh(i-1,x)+sum(v[j]*hh(i,x[:j]+(w-1,)+x[j+1:]) for j,w in enumerate(x) if w and v[j])
    @cache
    def moment(x):return Q(hh(len(vv),x)*prod(map(factorial,x)),rising(len(states),sum(x)))
    @cache
    def gp(h):return [(tuple(map(int,u)),int(c)) for u,c in (g**h).terms()]
    @cache
    def M(e,h,p):
        return sum((c*moment(tuple(i+j for i,j in zip(e,u))+(p,)) for u,c in gp(h)),Q(0))/d**(h+p)
    return M,hh
def integrated(pol,fac,states,g,d):
    # Each short normal pair contributes b K_s/2. Expand q^2 by differentiating
    # the scalar long Gaussian with a radial source and all tangential means fixed.
    D=defaultdict(Q)
    for u,c in pol.terms():
        x=tuple(map(int,u));b=x[-1]
        for r in range(b//2+1):
            e=x[:-1]+(b-2*r,);v=Q(int(c)*factorial(b),factorial(b-2*r)*4**r*factorial(r)*(r+1))
            for w,y in g.terms():
                D[tuple(i+int(j) for i,j in zip(e,w)),r]+=v*int(y)/d
            D[e,r+1]+=v*(11+2*sum(e)+2*r)
    M,H=moments(states,g,d);keys=defaultdict(Q);L=len(states)
    for (e,r),v in D.items():
        j=11-(L+2)+r+1
        if j<0 or not v:continue
        for h in range(j+1):
            w=Q((-1)**(sum(e)+j+h)*comb(j,h),factorial(j)*2**(r+1))*M(e,h,j-h)
            keys[j,sum(e),r,0,h]+=w*v
    ans=sum((v*projective(L,*key) for key,v in keys.items()),Q(0))
    return fac*Q(-6811776,2)*ans,dict(long_moments=len(D),dirichlet_states=H.cache_info().currsize,projective_keys=sum(bool(v) for v in keys.values()))
def doublefactor(n):return prod(range(n,0,-2))
def rising2(x,d):return prod(x+2*i for i in range(d))
def gaussian_check(r,nu):
    # Independent O(2) circle tensor projection of the distinguished fixed normal;
    # Wishart moments of two independent nu-dimensional Gaussians.
    out=Q(0)
    for A in (0,2):
        for B in range(0,2*r+1,2):
            n=(A+B)//2;u=(2-A)//2;v=(2*r-B)//2
            tang=Q(comb(2,A)*comb(2*r,B)*doublefactor(2*u-1)*doublefactor(2*v-1)*(-1)**n,2**(r+1))
            for j in range(0,min(A,B)+1,2):
                i,k=(A-j)//2,(B-j)//2
                count=Q(factorial(A)*factorial(B),factorial(j)*2**(i+k)*factorial(i)*factorial(k))
                moment=Q(rising2(nu,i+j//2)*rising2(nu,k+j//2)*doublefactor(j-1),rising2(nu,j//2))
                out+=tang*count*moment/rising2(2,n)
    return out
def validate():
    from flint import fmpq_poly
    for r in range(7):
        # Degree <= r+1; exact Newton interpolation of the independent Wishart polynomial.
        pts=[gaussian_check(r,i) for i in range(2,r+4)];p=fmpq_poly([]);b=fmpq_poly([1]);u=fmpq_poly([-2,1])
        for k in range(len(pts)):
            p+=b*str(pts[0]) if False else b*pts[0].numerator/pts[0].denominator
            pts=[y-x for x,y in zip(pts,pts[1:])];b=b*(u-k)/(k+1)
        assert p(2)==0 and Q(str(2*p.derivative()(2)))==-Q(factorial(2*r),2*4**r*factorial(r)*(r+1))
def run(i=0):
    z=json.loads((TRACK/'work/A0012-actual-cs.json').read_bytes())['examples'][i];row,o,a,path=z[:4]
    st=perf_counter();pol,fac,ring=tracepoly(row,o,a,tuple(path));secs=perf_counter()-st
    states,g,d=geometry(path,ring);ans,n=integrated(pol,fac,states,g,d);validate()
    return dict(fixture=row,orientation=o,axis=a,path=path,normal_residue=str(ans),ordinary_strict='0 (entire boost -2 trace is zero)',
      fraction_from_actual_input=str(fac),trace_terms=len(pol.to_dict()),degree=pol.total_degree().__int__(),polynomial_seconds=secs,
      integration_and_checks_seconds=perf_counter()-st-secs,counts=n,normal_Wishart_checks=7,
      scope='actual B10 one-point screened 10C tester, one labeled physical CS-long, Pauli-endpoint, RS-short word, before row/graph/action weights')
if __name__=='__main__':print(json.dumps(run(int(sys.argv[1]) if len(sys.argv)>1 else 0),indent=2))

