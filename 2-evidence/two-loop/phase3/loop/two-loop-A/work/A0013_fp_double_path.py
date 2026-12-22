"""Full ordinary commuting-SUSY ghost theta family with a bare three-form
and external rank-one Fourier modes distributed over its two spinor paths.
All cubic form-flux vertices, spin projectors, permutations and local degrees.
"""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import factorial as fac,comb,prod
from pathlib import Path
from time import perf_counter
import json,sys
from A0013_covariance_log import (controls,generator,pole_generator,coefficient,angular,fmpq,fmpq_mpoly_ctx,fmpz_mpoly_ctx,
    Q as frac,pyq,scalar,rising,radial,S as Source,product_series,power,unit as qunit)
from A0013_fp_form_endpoints import kraw
from A0013_angular_transfer import odd
from A0013_summed_paths import bitset

ROOT=Path(__file__).resolve().parent
F=fmpz_mpoly_ctx.get(('x','B','O'));X,B,O=F.gens();z=F.constant(0);one=F.constant(1)
E=fmpz_mpoly_ctx.get(('x','y','b0','b1','b2','o0','o1','o2','d0','d1'))
Y=E.gens();null=E.constant(0)
QSch=fmpq_mpoly_ctx.get(('a','b','c'))
def weights(n):
    a=(1,3,4,5,7,9,-2,-3,-8,-16)
    if n==10:return a
    return a[:n-1]+(-sum(a[:n-1]),)
def signs(m,j):return -1 if (m>>(j+1)).bit_count()%2 else 1

def path_source(prev,K,m,cap):
    # Move the two equal four-blades in each pair to one side. Conjugation
    # reflects e and b, while the seven complementary components are fixed.
    s=(-1)**m
    out={}
    for mask,row in prev.items():
        for j,f in enumerate((s*X,s*one,one)):
            k=mask^(1<<j);d=out.setdefault(k,[z]* (cap+1));sg=signs(mask,j)
            metric=(one,B,O)[j] if mask&(1<<j) else one
            v=sg*metric*f;v1=sg*s*K*metric if j==0 else z
            for h in range(cap+1):
                d[h]+=v*row[h]
                if h and v1:d[h]+=v1*row[h-1]
    for d in out.values():
        for h in range(1,cap+1):
            d[h]-=(2*K*X)*d[h-1]
            if h>=2:d[h]-=K*K*d[h-2]
    return {k:v for k,v in out.items() if any(v)}

def all_paths(ws,cap,max_size):
    n=len(ws);start={1:[X]+[z]*cap,2:[one]+[z]*cap,4:[one]+[z]*cap}
    out={0:start};mom={0:0}
    for S in range(1,1<<n):
        if S.bit_count()>max_size:continue
        bit=S&-S;mom[S]=mom[S^bit]+ws[bit.bit_length()-1]
        prev={};bits=S
        while bits:
            l=bits&-bits;bits^=l
            for mask,row in out[S^l].items():
                d=prev.setdefault(mask,[z]*(cap+1))
                for j in range(cap+1):d[j]=d[j]+row[j]
        out[S]=path_source(prev,mom[S],S.bit_count(),cap)
    def ordered(seq):
        d=start;p=0
        for m,i in enumerate(seq,1):
            p+=ws[i];d=path_source(d,p,m,cap)
        return d
    return out,ordered

def sewvec(poly,size,d,axis):
    # Multiply by -2 r.X, r=-k-l; the kernel uses the product divided by 4.
    res=null
    for mask in (1,2,4):
        row=poly.get(mask)
        if row is None:continue
        coeffs={}
        for u,value in row[d].terms():
            e,b,o=map(int,u);qdeg=e+2*(b+o)+int(mask!=1)
            a=qdeg+size+1+d
            assert a%2==0
            key=[0]*10;key[axis]=e;key[2+axis]=b;key[5+axis]=o;key[8+axis]=a//2
            coeffs[tuple(key)]=int(value)
        p=E.from_dict(coeffs)
        if mask==1:res+=2*(Y[0]+Y[1])*p
        else:
            j=2 if mask==2 else 5
            res+=(Y[j+axis]-Y[j+1-axis]+Y[j+2])*p
    return res

def strict_series(g,n):
    aa,cc,bb=g
    D=[]
    for x,y,z in (Source.gens()[:3],Source.gens()[3:]):
        x=x+z;y=y+z
        D.append([qunit,-2*(aa*x+2*cc*z+bb*y),4*(aa*bb-cc*cc)*(x*y-z*z)])
    return product_series(power(D[0],Q(-3,2),n),power(D[1],Q(-7,2),n),n)
def g_at(i,j):return (i+j,-j,1+j)

class NormalMoments:
    def __init__(self,m,method):
        self.m=m;self.method=method;self.tables={}
        if method in ('log','strict','pole'):
            build={'log':generator,'pole':pole_generator,'strict':strict_series}[method]
            self.tables={(i,j):build(g_at(i,j),m) for i in range(m+1) for j in range(m+1-i)}
    @cache
    def poly(self,exps):
        m=sum(exps);assert m<=self.m
        if not m and self.method!='strict':return QSch.constant(0)
        ct={}
        for i in range(m+1):
            for j in range(m+1-i):
                ct[i,j]=angular(exps,g_at(i,j),self.method=='pole_angular') if self.method in ('angular','pole_angular') else coefficient(self.tables[i,j],exps)
        # Newton interpolation on the lower triangle at a=1. Homogenize to degree m.
        xy=fmpq_mpoly_ctx.get(('b','c'));v,w=xy.gens();P=xy.constant(0)
        fallx=xy.constant(1)
        for i in range(m+1):
            fally=xy.constant(1)
            for j in range(m+1-i):
                delta=sum(((-1)**(i-x+j-y)*comb(i,x)*comb(j,y)*ct[x,y] for x in range(i+1) for y in range(j+1)),Q())
                if delta:P+=fmpq(delta.numerator,delta.denominator)*fallx*fally
                fally=fally*(w-j)/(j+1)
            fallx=fallx*(v-i)/(i+1)
        val=QSch.from_dict({(m-int(i)-int(j),int(i),int(j)):c for (i,j),c in P.terms()})
        return val

@cache
def tang(i,j):
    return QSch.from_dict({tuple(map(int,e)):int(v) for e,v in scalar((0,)*i+(1,)*j).terms()})
@cache
def project(abc,e):
    n=sum(e);assert sum(abc)==11+n
    return Q(prod(rising(a,j) for a,j in zip(abc,e)),2**n)*radial(11+2*n,*(a+j for a,j in zip(abc,e)))
def eval_source(polys,method):
    maxdeg=int(max(sum(e[2:8]) for e,c in polys.terms()))
    tab=NormalMoments(maxdeg,method);group={}
    for key,mul in polys.terms():
        x,y,*last=map(int,key);exps=tuple(last[:6]);abc=(*last[6:],1)
        if (x+y)%2:continue
        assert sum(abc)==11+(x+y)//2+sum(exps)
        pol=tab.poly(exps)*tang(x,y)
        if pol:group[abc]=group.get(abc,QSch.constant(0))+int(mul)*pol
    value=Q()
    for abc,P in group.items():
        for e,c in P.terms():value+=pyq(c)*project(abc,tuple(map(int,e)))
    return value,dict(normal_keys=tab.poly.cache_info().currsize,Schwinger_bins=len(group),
        reduced_beta_keys=sum(len(p) for p in group.values()),max_quadratic_degree=maxdeg)

def run(n,s,mode,method):
    controls();st=perf_counter();ws=weights(n);cap=20-n;assert s%2==0 and (n-s)%2==0
    D,ordered=all_paths(ws,cap,0 if mode=='word' else max(s,n-s));p1=perf_counter()
    P=null;partitions=0
    rows=[tuple(range(s))] if mode=='word' else combinations(range(n),s)
    for ids in rows:
        m=bitset(ids);rest=((1<<n)-1)^m
        if mode=='word':
            q0=ordered(ids);q1=ordered(i for i in range(n) if i not in ids)
        else:q0=D[m];q1=D[rest]
        for d in range(cap+1):
            P+=sewvec(q0,s,d,0)*sewvec(q1,n-s,cap-d,1)
        partitions+=1
    p2=perf_counter();a,rec=eval_source(P,method)
    # Common form unit norm; absorb the external hard momenta in the F insertions.
    cycle_sign=(-1)**(n-s+1)  # The directed ghost returns on path l; its propagators carry -l.
    ans=cycle_sign*32*Q(-2*kraw(0,9),4)*prod(ws)*a
    if n==10 and s==10 and mode=='word' and method=='strict':
        archive=json.loads((ROOT/'A0012-multiray-fp-1.json').read_bytes())
        assert ans==Q(archive['strict']),(ans,archive['strict'])
    return dict(n=n,path_sizes=[s,n-s,0],mode=mode,method=method,momenta=ws,
        labelled_orders=1 if mode=='word' else fac(n),label_partitions=partitions,
        numerator_monomials=len(P),reduction=rec,period=str(ans),background_seconds=p1-st,
        sew_seconds=p2-p1,normal_and_projective_seconds=perf_counter()-p2,seconds=perf_counter()-st,
        units='Bare internal three-form, two oriented commuting SUSY paths, unit common C, 32-spin trace, trivial propagator denominators normalized as in A12. Includes all selected Fourier labels, strips shared external coupling, loop-statistics and automorphism. Other physical and ghost species are outside this named family.')
if __name__=='__main__':print(json.dumps(run(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],sys.argv[4]),indent=2))
