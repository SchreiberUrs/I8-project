"""Integrate the complete two-CS, two-Pauli, seven-mark Maxwell path in the rank-six plane."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
import gzip
from itertools import product
from math import comb, factorial as fac, prod
from B21_common import WORK, controls, record, timing, sha256, perf_counter, process_time, json
from B21_polynomial import PAIRS, COEF, DENS, rows

N=2
D=11
SHORT=F(-1,245760)  # covariance coefficient of the one-loop massless bubble divided by pi^(3/2)
DUAL=(5,6,7,8,4,0,1,2,3,9,10)  # adapted variables 4=b and 10=c are normal, 9=a tangent with a.a=-1
AXES=(4,9,10)


def dfact(n):
    return prod(range(n,0,-2)) if n>=0 else 1


def gaussian_normals(i,j):
    return 0 if i%2 or j%2 else dfact(i-1)*dfact(j-1)


def transverse(v,i,j,part):
    if (i+j)%2: return F(0)
    h=(i+j)//2
    g=gaussian_normals(i,j)
    if part=='isotropic':return F(g) if v==0 else F(0)
    if part=='outer':
        return 7*g*sum((F(2,N+2*t) for t in range(h)),F()) if v==0 else F()
    if part!='short':raise ValueError(part)
    # e=(b z-c n)/sqrt(b^2+c^2), with n=e4+e9/2. Mixed and nn maps use 2n.
    if v==0:return F(2*g,N-1)
    if v==1:return F(-2*gaussian_normals(i+2,j),(N-1)*(N+i+j))
    if v==2:return F(gaussian_normals(i+1,j+1),(N-1)*(N+i+j))
    return F(-gaussian_normals(i,j+2),2*(N-1)*(N+i+j))


@cache
def tangential_wick(axes):
    if not axes:return 1
    i=axes[0];s=0
    for j in range(1,len(axes)):
        if axes[j]==DUAL[i]:
            s+=(-1 if i==9 else 1)*tangential_wick(axes[1:j]+axes[j+1:])
    return s


@cache
def axis_basis(index,t):
    # k = sum k_j e_j + a (t u-v/(2t)) + b (t u+v/(2t)) + c z.
    if index==4:return ((4,t),(9,t))
    if index==9:return ((4,1/(2*t)),(9,-1/(2*t)))
    return ((index,1),)


def numerator(coefficients, p, P, occupied, order):
    poly=Counter()
    for v,o,a,b,l,z in coefficients:
        if (v,o)!=(occupied,order):continue
        left=PAIRS[a];i,j=PAIRS[b]
        for usei,usej,usel in product(range(2),repeat=3):
            mult=(1 if usei else P[i])*(1 if usej else P[j])*(1 if usel else p[l])
            if mult:
                key=tuple(sorted(left+((i,) if usei else ())+((j,) if usej else ())+((l,) if usel else ())))
                poly[key]+=z*mult
    return {k:v for k,v in poly.items() if v}


def adapted(poly,t):
    out=Counter()
    for ks,z in poly.items():
        for packet in product(*(axis_basis(i,t) for i in ks)):
            key=tuple(sorted(i for i,v in packet))
            out[key]+=z*prod(v for _,v in packet)
    return {k:v for k,v in out.items() if v}


def mean_and_covariance(poly,v,p,P,part):
    # If the Laurent calculation uses a Feynman mean, insert (-1)^(x+y) at the end.
    out=Counter()
    for slots,coefficient in poly.items():
        i=slots.count(4);j=slots.count(10);w=transverse(v,i,j,part)
        if not w:continue
        t=tuple(k for k in slots if k not in (4,10))
        for flags in product(range(3),repeat=len(t)):
            contracted=tuple(i for i,f in zip(t,flags) if f==0)
            if len(contracted)%2:continue
            wk=tangential_wick(contracted)
            if not wk:continue
            alpha=flags.count(1);beta=flags.count(2)
            c=prod(p[k] if f==1 else P[k] for k,f in zip(t,flags) if f)
            if c:
                h=(len(contracted)+i+j)//2
                out[len(slots),h,alpha,beta]+=coefficient*w*wk*c
    return {k:v for k,v in out.items() if v}


@cache
def half_gamma(q):
    # Return Gamma(1/2+q)/sqrt(pi) for integer q.
    if q==0:return F(1)
    if q>0:return F(2*q-1,2)*half_gamma(q-1)
    return half_gamma(q+1)/F(2*q+1,2)


@cache
def simplex(h,b,c,mass):
    # The propagator exponents after the short bubble are a=2-d/2,1,1.
    # Both single external spin momenta are null. F(x)=mass*x0*x2 exactly.
    q=7+h
    beta=half_gamma(q-4)*fac(b)*fac(q+c)/(half_gamma(-4)*half_gamma(2*q+b+c-2))
    res=F((-1)**(q+b+c)*mass**q,2**(h+1)*fac(q))
    return SHORT*beta*res


@cache
def sphere(d,h,x,y,mass):
    # Independently select r^(-1-4 epsilon) at infinity on the strict eleven-sphere.
    assert d==2*h+x+y
    total=F()
    for a in range(15+d):
        for j in range((14+d-a)//2+1):
            b=14+d-a-2*j
            if a<x:continue
            g=a-x
            if b<y+g or (b-y-g)%2:continue
            f=(b-y-g)//2
            n=(d+a+b)//2
            expo=F(mass,2)**(f+g)/(fac(g)*fac(f))
            ss=prod(11+2*l for l in range(n))
            total+=F((-1)**(a+b+j)*2**(a+b)*comb(b+j,j)*mass**j*fac(a)*fac(b),ss)*expo
    return SHORT*total/(2*half_gamma(5))


def integrate(jets,mass):
    sch=F();rad=F()
    for (d,h,b,c),value in jets.items():
        one=simplex(h,b,c,mass);two=sphere(d,h,b,c,mass)
        assert one==two,((d,h,b,c),one,two)
        sch+=value*one;rad+=value*two
    assert sch==rad
    return sch


def go():
    controls();start,cpu=perf_counter(),process_time()
    site=json.loads((WORK/'B21-site.json').read_bytes());ps=site['momenta'][-2:]
    P=tuple(a+b for a,b in zip(*ps));mass=sum(P[i]*P[j] for i,j in enumerate((5,6,7,8,9,0,1,2,3,4,10)))
    assert mass and all(sum(p[i]*p[j] for i,j in enumerate((5,6,7,8,9,0,1,2,3,4,10)))==0 for p in ps)
    cf=rows(gzip.decompress(COEF.read_bytes()));den=int(gzip.decompress(DENS.read_bytes()).splitlines()[0])
    table=[];group=Counter();shared=set();polycount=[]
    for o,p in enumerate(ps):
        for v in range(4):
            controls()
            pp=numerator(cf,p,P,v,o)
            poly=adapted(pp,F(1))
            polycount.append([o,v,len(pp),len(poly)])
            for part in (('isotropic','outer','short') if v==0 else ('short',)):
                jets=mean_and_covariance(poly,v,p,P,part)
                shared.update(jets)
                val=integrate(jets,mass)
                if part=='isotropic':assert not val
                # The full Wick scalar contraction of both CS endpoints gives det(eta)*20.
                # Direction of the omitted form leg at the second Pauli vertex and
                # the Maxwell inverse mark each contribute a minus. Spin exchange is graded.
                factor=F(-20*(-1)**o,81*den)
                contribution=factor*val
                table.append(dict(spin_order=o,axis_block=v,part=part,jet_coefficients=[
                    [*k,str(c)] for k,c in sorted(jets.items())],scalar_integral_over_pi=str(val),
                    signed_contribution_over_pi=str(contribution)))
                if part!='isotropic':group[o,part]+=contribution
    totals=[sum(group[o,z] for z in ('outer','short')) for o in range(2)]
    assert sum(totals),totals
    # Reflect the whole marked edge. k -> -k exchanges which spinor is next
    # to the short bubble. The odd spin propagator and the Grassmann exchange cancel.
    oriented=sum(totals)
    complete=3*2*oriented
    result=dict(momentum_rank=6,plane_normal_basis=['e4+e9/2','e10'],cluster_mass=mass,
         full_numerator_density=polycount,period_functions=len(shared),
         distinct_period_keys=[list(k) for k in sorted(shared)],terms=table,
         signed_spin_orders_over_pi=list(map(str,totals)),fixed_path_endpoint_order_sum_over_pi=str(oriented),
         labelled_twelve_placements_over_pi=str(complete),with_two_CS_theta_factor_minus_one_twelfth_over_pi=str(-complete/12),
         scope='Both cubic CS endpoints are full. All seven bosonic waves dress one Maxwell insertion on a single three-form path, together with both external Pauli switches; other two paths carry free three-form inverses. Four allowed placements per path including both spin orders and the reverse placement, times three paths. The coefficients are the finite ambient-minus-plane primitive. Pauli and CS action constants are stripped as in A21; the 1/81 spin numerator normalization and exchange signs are included.')
    return result,dict(wall_seconds=perf_counter()-start,cpu_seconds=process_time()-cpu)


if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('--verify',action='store_true');v=cli.parse_args().verify
    result,clocks=go();print(result['signed_spin_orders_over_pi'],result['labelled_twelve_placements_over_pi'],flush=True)
    print(record('path-integral',result,v),flush=True);timing('path-integral',clocks,v)

