"""One original-chart value and two regular projector residues for every nine-field upper placement."""
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement,product
from functools import cache
from math import prod,isqrt
from time import perf_counter
import json,sys
import A0021_ranktwo as pen
from A0019_eleven_volume import vec,blade,wedge,iv,dual
from A0019_upper_tensor import sd,evaluate
from A0012_boson_response import stress,trh
from A0019_upper_pencil import add,sc,ip,controls,ROOT
from flint import fmpq_mat
U=pen.U;W=(-5,1,0,6,0);X=pen.X1
def ell(c,x):return 2*x[4]*pen.dot(c,x)
def roots(x):
    out=[]
    for h in pen.H[:8]:
        a=pen.dot(U,h);b=pen.dot(W,h);c=add(sc(b,U),sc(-a,W))
        out.append(ell(c,X)/ell(c,x))
    return out
def pencil(short=False):
    # Keep one pole ratio equal to one. The other two are made reciprocal squares by
    # a rational secant of the conic through (1,1).
    rs=[]
    for h in pen.H[:8]:
        a=pen.dot(U,h);b=pen.dot(W,h);v=add(sc(b,U),sc(-a,W))
        rs.append(v[0]/ell(v,X))
    d,e=sorted(set(rs)-{0});assert len(set(rs))==3
    for t in ([Q(-3,2)] if short else [])+[Q(i,j) for j in range(1,12) for i in range(-5,8) if i]:
        if not e-d*t*t:continue
        y=2*(d*t-e)/(e-d*t*t);a=1+y;b=1+t*y
        if not a or not b or a*a==1 or b*b==1:continue
        lam=(a*a-1)/d;assert (b*b-1)/e==lam
        x=add(X,sc(lam/(2*X[4]),[1,0,0,0,0]))
        if ell(U,x)<=0:continue
        rp=roots(x)
        if all(isqrt(z.numerator)**2==z.numerator and isqrt(z.denominator)**2==z.denominator for z in rp):break
    else:raise ArithmeticError('square pole chart')
    a,b,c,d=ell(U,X),ell(W,X),ell(U,x),ell(W,x);D=a*d-b*c;assert D
    def point(z):
        s=2*(z*d-b)/D;t=2*(a-c*z)/D
        v=add(sc(s,U),sc(t,W));assert ell(v,X)==2*z and ell(v,x)==2
        return s,t,v
    sites=[]
    for i in range(2,80):
        s,t,v=point(Q(i*i));mi=min(abs(pen.dot(v,add(*(pen.H[j] for j in I)))) for k in range(1,8) for I in combinations(range(8),k))
        if mi and s and t:sites.append((i,s,t,v,mi))
        if len(sites)==12:break
    assert len(sites)==12
    zs=[Q(i*i) for i,*_ in sites];z0=a/c;fac=2/c
    A=fmpq_mat([[str(z**k) for z in zs] for k in range(-6,6)])
    sol=A.solve(fmpq_mat([[str(fac*z0**k if k<0 else 0)] for k in range(-6,6)]))
    w=[Q(str(sol[i,0])) for i in range(12)]
    return x,rp,point,sites,w,z0,fac
def weighted(a,b):return sum(x*y for x,y in zip(a,b))
def singleton(x,sites,w,z0,fac,point,leg):
    mu=lambda z:2*pen.dot(point(z)[2],pen.H[leg]);root=roots(x)[leg]
    assert mu(root)==0 and mu(0) and mu(1)!=mu(0)
    denom=[mu(Q(i*i)) for i,*_ in sites];h=sum(v/m for v,m in zip(w,denom));orig=mu(z0)
    # F1=A(1/z)/mu, F2=B(z)/mu, deg A,B <=6.
    # The residues below are the values of mu*F, so the pole kernel is 1/mu.
    coeff=(fac,h-fac/orig,-h)
    for k in range(7):
        l1=weighted(w,[Q(i*i)**(-k)/v for (i,*_),v in zip(sites,denom)])
        l2=weighted(w,[-Q(i*i)**k/v for (i,*_),v in zip(sites,denom)])
        assert l1==fac*z0**(-k)/orig+coeff[1]*root**(-k)
        assert l2==coeff[2]*root**k
    return mu,root,coeff
def tree(f,oa,j,s,t,x):
    z,Hm=pen.site(f,oa,s,t,W);p,forms,normal,b,m=z
    bf=wedge(blade(p[b]),forms[b]);nf=wedge(blade(p[j]),forms[j]);T=stress(bf,nf)
    tr=Q(trh(T),9)
    if tr:
        for i in range(11):T[i,dual(i)]=T.get((i,dual(i)),0)-tr
    H={k:-v for k,v in T.items() if v}
    pm=dict(p[b])
    for i,v in p[j].items():pm[i]=pm.get(i,0)+v
    ps={l:p[l] for l in range(10) if l not in (j,b)};ps[b]=pm
    return ps,{l:forms[l] for l in ps if l!=b},H,normal(x)
def val_factor(Z,field,args):
    p,F,H,n=Z;v=[n if i==-1 else p[i] for i in args]
    if field in F:return iv(F[field],*v).get(0,0)
    a,b=v
    return sum(w*a.get(dual(i),0)*b.get(dual(j),0) for (i,j),w in H.items())
def find_tensor(Z1,Z2):
    # The six occurrences of n give three copies of the full normal projector: pair
    # each with a three-form, which has no e0 component. All remaining 20 indices
    # are contracted with actual derivatives on the nine local fields.
    ps,F,H,n=Z1;tests={}
    for f in ps:
        cs=combinations if f in F else combinations_with_replacement
        opts={}
        for t in range(2 if f in F else 3):
            for k in cs(sorted(ps), (3 if f in F else 2)-t):
                args=(-1,)*t+k
                if val_factor(Z1,f,args) and val_factor(Z2,f,args):opts[t]=args;break
        if not opts:return
        tests[f]=opts
    for t in product(*(sorted(o) for o in tests.values())):
        if sum(t)==6:return [[j,list(tests[j][k])] for j,k in zip(tests,t)]
def reading(z,op):return prod(val_factor(z,i,args) for i,args in op)/sd(z[-1],z[-1])**3
def main():
    st=perf_counter();controls();x,rp,point,sites,w,z0,fac=pencil('short' in sys.argv);ref=json.loads((ROOT/'A0019-upper-tensor.json').read_bytes())
    q=[];mixed=0
    for (i,s,t,c,mi),wt in zip(sites,w):
        controls()
        d=[]
        for normal in (X,x):
            for oa in range(8):
                z,h=pen.site(ref['fixture'],oa,s,t,W)
                assert not any(pen.mixed(z,h,normal));mixed+=3
                if oa==ref['orientation_axis']:d.append(evaluate(z,z[2](normal),ref['ordered_operator']))
        G=pen.gram(c);det=ip(X,X,G)*ip(x,x,G)-ip(x,X,G)**2;assert det<0
        q.append(dict(node=i,s=str(s),t=str(t),weight=str(wt),minimum_mass_pairing=str(mi),normal_Gram_determinant=str(det),
            leading_tensors=list(map(str,d))))
    top=sum(wt*(Q(v['leading_tensors'][0])-Q(v['leading_tensors'][1])) for wt,v in zip(w,q))
    assert top==Q(3,1408)
    rows=[]
    for j in range(8):
        mu,root,co=singleton(x,sites,w,z0,fac,point,j);rows.append(dict(leg=j,square_pole=str(root),
            rational_sqrt=str(Q(isqrt(root.numerator),isqrt(root.denominator))),mu_affine=[str(mu(0)),str(mu(1)-mu(0))],
            original_weight=str(co[0]),first_numerator_weight=str(co[1]),second_numerator_weight=str(co[2])))
    physical=[]
    for j in (0,2,4,5,6,7):
        mu,root,co=singleton(x,sites,w,z0,fac,point,j);sp,tp,_=point(root);s0,t0,_=point(z0)
        done=False
        for f in (0,1,164,91):
            for oa in (0,1,2,3,4,5,6,7):
                a=tree(f,oa,j,s0,t0,X);u=tree(f,oa,j,sp,tp,X);op=find_tensor(a,u)
                if not op:continue
                g=tree(f,oa,j,sp,tp,x);v=reading(u,op);vv=reading(g,op)
                if not v:continue
                # Current denominator has the additional sign of the chosen incoming charged momentum.
                sgn=pen.H[8+oa//4][4];checked=[]
                for i,s,t,c,mi in sites:
                    checked.append([reading(tree(f,oa,j,s,t,norm),op)/(sgn*mu(i*i)) for norm in (X,x)])
                before=sum(ww*(d[0]-d[1]) for ww,d in zip(w,checked))
                after=(co[0]*reading(a,op)/mu(z0)+co[1]*v+co[2]*vv)/sgn
                assert before==after
                if before:
                    physical.append(dict(merged=j,fixture=f,charged_orientation_axis=oa,ordered_nine_field_tensor=op,
                        two_cleared_root_values=[str(v),str(vv)],original_cleared=str(reading(a,op)),direct=str(before),
                        three_evaluations=str(after),raw_values=[list(map(str,d)) for d in checked]));done=True;break
            if done:break
        if len(physical)>=3:break
    assert len(physical)>=1
    print(json.dumps(dict(second_normal=list(map(str,x)),alternative_Gram_direction=list(map(str,W)),nodes=q,
        target_chart_coordinate=str(z0),target_scale=str(fac),singleton_poles=rows,distinct_poles=len(set(rp)),
        monomial_tests=8*14,actual_nine_field_controls=physical,all_regular_one_charge_tests=6096,
        regular_mixed_grade_minus_two_tests=mixed,leading_original=str(top),seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

