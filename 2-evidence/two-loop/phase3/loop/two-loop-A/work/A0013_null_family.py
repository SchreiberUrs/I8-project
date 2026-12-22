"""Physical on-shell noncollinear lower D0 probes for the complete C bubble.
Independent two-loop normal continuation at arbitrary common-form tilt.
"""
from itertools import permutations,combinations
from fractions import Fraction as Q
from functools import cache
from math import comb,factorial,prod,gcd,lcm
from time import perf_counter
import json,sys
from A0013_summed_paths import summed,canon,ordered_symbol
from A0013_bubble_transfer import (algebra,shifts,longtrace,project,oned,SHORT,BUBBLE,
    moments,dtype,odd,sphere,hnum,legendre_int,controls)

def massless(n):
    ts=(0,1,-1,2,-2,3,-4,6,-5,8)[:n]
    # Multiply the barycentric weights by a polynomial of degree <=n-4.
    # The first three moments still sum to zero; vary the numerator to avoid
    # soft subsets in the larger tests. All these momenta are rational and null.
    qs=[Q(1 if n==4 else (97+t)**max(1,n-5),prod(t-u for u in ts if t!=u)) for t in ts]
    d=lcm(*(v.denominator for v in qs))
    w=[int(q*d) for q in qs];g=gcd(*w);w=[x//g for x in w]
    ps=[(a*(1-t*t),2*a*t,a*(1+t*t)) for a,t in zip(w,ts)]
    norm=lambda q:q[0]**2+q[1]**2-q[2]**2
    assert not any(map(norm,ps)) and not any(map(sum,zip(*ps)))
    channels=[]
    for m in range(2,n-1):
        for ids in combinations(range(n),m):
            q=tuple(map(sum,zip(*(ps[i] for i in ids))));assert any(q)
            channels.append(norm(q))
    assert all(channels)
    return ps,min(map(abs,channels)),len(channels)

@cache
def laurent(j):
    return -Q(comb(2*j,j-1),4**j) if j else Q()
@cache
def angular_pole(j):
    v=Q()
    for ell in range(2,2*j+1,2):
        P=legendre_int(ell)
        a=Q(2*ell+1,2**ell)*sum(Q(c*comb(j,i)*(-1)**i,ell-2*h+2*i+1) for h,c in enumerate(P) for i in range(j+1))
        b=sum((Q(c*comb(ell-2*h,(ell-2*h+2)//2),2**(2*ell-2*h)) for h,c in enumerate(P) if ell-2*h>=2),Q())
        v-=a*b*Q(2,ell*(ell+1))
    return v
def transfer(terms):
    ans=Q()
    for e,m,v in terms:
        _,p=moments(3,e,m)
        ans+=v*sum(coeff*angular_pole(j) for j,coeff in enumerate(p))
    return ans*SHORT*BUBBLE

@cache
def projected_product(a,b):
    return sum(((-1)**j*comb(a,j)*laurent(b+j) for j in range(a+1)),Q())
@cache
def tilted(i,j,h):
    # N tangent, U,W strict normals. Rotate the C axis in span(N,U).
    v=Q()
    for a in range(2*i+1):
        for b in range(2*j+1):
            if (a+b)%2:continue
            na=i+(b-a)//2;nb=j+(a-b)//2
            f=((-1)**b*comb(2*i,a)*comb(2*j,b)*odd(2*i+2*j-a-b-1)*odd(a+b-1)*odd(2*h-1))
            v+=f*hnum((a+b)//2+h)*projected_product(na,nb)
    return v
@cache
def tilt_moment(b,o,k):
    return sum((comb(b,i)*sphere(2,b-i)*comb(o,j)*comb(o-j,h)*sphere(6-k,o-j-h)*tilted(i,j,h)
                for i in range(b+1) for j in range(o+1) for h in range(o-j+1)),Q())
def diff(poly,k):
    from itertools import product
    E={}
    for powers,coeff in poly.terms():
        *a,b,o=map(int,powers);v=int(coeff)*tilt_moment(b,o,k)
        if not v:continue
        for ys in product(*(oned(j,s) for j,s in zip(a,dtype(k)))):
            key=(tuple(z[0] for z in ys),b+o+sum(z[1] for z in ys));w=prod(z[2] for z in ys)
            E.setdefault(key,[0,Q()])[1]+=v*w
    return E
def independent(ps):
    k=len(ps[0]);states=shifts(ps);_,X,B,O=algebra(k)
    T,_=longtrace(k,ps,states);q2=sum((s*x*x for s,x in zip(dtype(k),X)),B+O)
    high=diff(q2**2*T,k);low=diff(q2*T,k)
    v,_=project(states,[(0,0,high,-26,0),(0,1,high,Q(92,3),0),(0,2,high,Q(-92,3),0),
                      (1,0,low,Q(-1012,3),Q(-184,3))])
    assert v[0]==0
    return v[1]

def main(n,mode):
    controls();st=perf_counter();ps,margin,channels=massless(n)
    if mode=='word':
        rows=[]
        for ix in (tuple(range(n)),tuple(range(1,n))+(0,)):
            q=[ps[i] for i in ix];t=perf_counter()
            a=transfer(ordered_symbol(q));b=independent(q);assert a==b
            rows.append(dict(order=list(ix),period=str(a),seconds=perf_counter()-t))
        print(json.dumps(dict(fields=n,rank=3,momenta=ps,word_checks=rows,
            nontrivial_channels=channels,minimum_absolute_squared_mass=str(margin),seconds=perf_counter()-st),indent=2))
        return
    terms,count=summed(ps);v=transfer(terms);t=perf_counter()
    assert v
    checks=[];explicit=[]
    if mode=='all':orders=list(permutations(range(n)))
    elif mode=='sample':orders=[tuple(range(n)),(1,0,*range(2,n))]
    elif mode=='sum':orders=[]
    else:raise ValueError(mode)
    for ix in orders:
        controls();q=[ps[i] for i in ix];poly=ordered_symbol(q);w=transfer(poly);b=independent(q)
        assert w==b,(ix,w,b)
        checks.append([list(ix),str(b)]);explicit.extend(poly)
    if mode=='all':
        assert canon(terms)==canon(explicit) and sum(Q(v) for _,v in checks)==v
    print(json.dumps(dict(fields=n,rank=3,signature=[1,1,-1],ordinary='physical transverse three-form on each strictly null tangent momentum',
        momenta=ps,nontrivial_channels=channels,minimum_absolute_squared_mass=str(margin),
        labelled_long_orders=factorial(n),complete_short_channels=4,period_minus_two=str(v),
        transfer_counts=count,transfer_seconds=t-st,independent_word_controls=checks,
        independent_seconds=perf_counter()-t,seconds=perf_counter()-st,
        units='Same complete bare C bubble action weights and projective convention as NOTE-3. The common C has two fixed tangent axes and one axis rotated for the boost-minus-two coefficient. Only this graph family at this physical test is evaluated.'),indent=2))
if __name__=='__main__':main(int(sys.argv[1]),sys.argv[2])
