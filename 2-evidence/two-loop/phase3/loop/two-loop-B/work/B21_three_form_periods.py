"""Two-normal tensor kernels through six loop momenta for three arbitrary form Hessian marks."""
import argparse
from collections import Counter
from fractions import Fraction as F
from functools import cache
from io import BytesIO
from itertools import combinations,product
from math import lcm,prod
from B21_common import WORK,controls,record,timing,perf_counter,sha256
from B21_three_periods import DUAL,TAN,simplex_terms,simplex,sphere,parameters
from B21_integrate import dfact,axis_basis,tangential_wick,gaussian_normals
from B21_even_two import AXES
from B21_mixed_inputs import integer,INT
from B21_kernels import save

OUT=WORK/'B21-three-form-moments.bin.gz'
SCALE=48
SCALARS=tuple((h,b,c) for h in (1,2,3) for b in range(7-2*h) for c in range(7-2*h-b))

@cache
def pairings(ids):
    if not ids:return (((),()),)
    first,*rest=ids;rs=tuple(rest)
    out=[(pairs,(first,)+means) for pairs,means in pairings(rs)]
    for j,x in enumerate(rs):
        out.extend(((((first,x),)+pairs),means) for pairs,means in pairings(rs[:j]+rs[j+1:]))
    return tuple(out)

def normal(i,j):
    if i==j==4:return 1,F(1)
    if i==j==9:return -1,F(1,4)
    if (i,j) in ((4,9),(9,4)):return 0,F(1,2)
    if i==j==10:return 0,F(1)
    return 0,F(0)

@cache
def projector(pairs):
    # Expanding normal and tangential covariance products gives the finite differences
    # of 2*d/dN log (N/2)_s at N=2: +1, -1/2, +1/3.
    out=F()
    for k in range(1,1<<len(pairs)):
        coef=F((-1)**(k.bit_count()-1),k.bit_count());charge=0
        for i,(a,b) in enumerate(pairs):
            if k>>i&1:
                c,q=normal(a,b);charge+=c;coef*=q
            else:coef*=int(DUAL[a]==b)
            if not coef:break
        if charge==1:out+=coef
    return out

@cache
def pattern(slots):
    axes=tuple(a for a,_ in slots)
    if axes.count(4)-axes.count(9)!=2 or axes.count(2)!=axes.count(7):return ()
    out=Counter()
    for pairs,means in pairings(tuple(range(len(slots)))):
        if not pairs or any(axes[i] not in TAN for i in means):continue
        val=projector(tuple(sorted(tuple(sorted((axes[i],axes[j]))) for i,j in pairs)))
        if val:out[len(pairs),tuple(sorted(slots[q] for q in means))]+=val*SCALE
    assert all(v.denominator==1 for v in out.values())
    return tuple((h,s,int(z)) for (h,s),z in out.items() if z)

def data(axes):
    size=len(axes)
    weights=[(a.count(4)-a.count(9),a.count(2)-a.count(7)) for a in axes]
    match={}
    for c,(q,t) in enumerate(weights):match.setdefault((q,t),[]).append(c)
    defs=[]
    for a,v in enumerate(axes):
        controls();wa,sa=weights[a]
        for b,u in enumerate(axes):
            wb,sb=weights[b]
            for c in match.get((2-wa-wb,-sa-sb),[]):
                slots=tuple(sorted([(i,0) for i in v+axes[c]]+[(i,2) for i in u]))
                pat=pattern(slots)
                if pat:defs.append(((a*size+b)*size+c,pat))
    return defs

def gaussian(axes):
    total=F()
    for terms in product(*(axis_basis(i,F(1)) for i in axes)):
        ids=[i for i,v in terms];b=ids.count(4);c=ids.count(10)
        if (b+c)%2:continue
        tang=tuple(sorted(i for i in ids if i not in (4,10)))
        H=sum((F(1,j) for j in range(1,(b+c)//2+1)),F())
        total+=prod(v for i,v in terms)*gaussian_normals(b,c)*tangential_wick(tang)*H
    return total

def main(verify,extra=False,odd=False):
    tic=perf_counter();controls();checks=[]
    for axes in ((4,4),(4,4,0,5),(4,4,4,9),(4,4,4,4,9,9),(4,4,4,9,10,10),(4,4,0,5,10,10),(4,4,2,7,0,5)):
        want=gaussian(axes);got=sum((projector(tuple(sorted(tuple(sorted((axes[i],axes[j]))) for i,j in pairs)))
                            for pairs,means in pairings(tuple(range(len(axes)))) if not means),F())
        assert got==want,(axes,got,want);checks.append([axes,str(want)])
    coeff={k:simplex_terms(*k) for k in SCALARS};den=lcm(*(v.denominator for z in coeff.values() for v in z.values()))
    for masses in ((0,-130,11),(215,-107,62),(0,0,21)):
        for h,b,c in SCALARS:assert simplex(h,b,c,*masses)==sphere(h,b,c,*masses)
    if odd:
        from B21_odd_periods import odd_data
        defs=odd_data()
    else:defs=data(AXES+[()] if extra else AXES)
    unique=sorted({(h,s) for _,row in defs for h,s,_ in row});ix={v:i for i,v in enumerate(unique)}
    f=BytesIO();w=lambda n:f.write(INT.pack(n));integer(f,SCALE*den);w(len(SCALARS))
    for key in SCALARS:
        z=coeff[key];w(len(z))
        for (i,j,k),v in z.items():
            for a in (i,j,k):w(a)
            integer(f,v*den)
    w(len(unique));mean_defs=[]
    for h,slots in unique:
        terms=Counter()
        for pt in product(range(3),repeat=len(slots)):
            if any(s==0 and not k for (_,s),k in zip(slots,pt)):continue
            factors=tuple(sorted(a+(11 if k==2 or (not k and s==1) else 0) for (a,s),k in zip(slots,pt)))
            terms[SCALARS.index((h,pt.count(1),pt.count(2))),factors]+=(-1)**(pt.count(1)+pt.count(2))
        clean=[(i,fs,z) for (i,fs),z in terms.items() if z];w(len(clean));mean_defs.append(clean)
        for k,fs,z in clean:
            w(k);w(z);w(len(fs))
            for i in fs:w(i)
    w(len(defs))
    for key,row in defs:
        w(key);w(len(row))
        for h,slots,z in row:w(ix[h,slots]);w(z)
    w(0)
    for p,P in (([2,3,0,-1,0,5,-3,0,7,0,0],[-4,5,0,3,0,8,-2,0,1,0,0]),
                ([4,6,0,1,0,2,-4,0,1,0,0],[2,-1,0,3,0,-6,4,0,8,0,0])):
        for z in p+P:w(z)
        masses=parameters(p,P);period=[int(den*simplex(*k,*masses)) for k in SCALARS]
        # An independent direct mean-polynomial recursion rather than the serialized monomial list.
        means={}
        for h,slots in unique:
            z={(0,0):1}
            for i,s in slots:
                v=Counter()
                for (a,b),c in z.items():
                    if s:v[a,b]+=c*(P[i] if s==1 else p[i])
                    v[a+1,b]-=c*p[i];v[a,b+1]-=c*P[i]
                z=v
            means[h,slots]=sum(v*period[SCALARS.index((h,a,b))] for (a,b),v in z.items())
        for key,row in defs:integer(f,sum(z*means[h,s] for h,s,z in row))
    raw=f.getvalue();save(WORK/'B21-odd-metric-moments.bin.gz' if odd else WORK/'B21-extra-even-moments.bin.gz' if extra else OUT,raw,verify)
    res=dict(raw_SHA256=sha256(raw).hexdigest(),raw_tensor_slots=len(defs),unique_moment_patterns=len(unique),
        Gaussian_adapted_normal_checks=checks,independent_sphere_and_simplex_checks=3*len(SCALARS),scalar_keys=list(SCALARS),
        description='All monomials in three CC Hessian routing polynomials with up to six loop-momentum factors. Each covariance pair has an ambient metric and a normal projection. At N=2 the coefficients of the products of one, two and three projected normal covariances are 1, -1/2 and 1/3. The two-charge component is independently checked by expanding into a real positive normal and its complementary Witt tangent. Scalar periods agree with the 11D ultraviolet sphere and the analytic simplex.')
    name='odd-metric-moments' if odd else 'extra-even-moments' if extra else 'three-form-moments'
    if odd:res['description']='Odd-spin metric/form triangle moments. The checked three-line covariance uses k, k+p at the middle switch, and k+P on the Rarita propagator. The two independent mean recursions, the two-normal tensor response and every scalar period are checked.'
    print(record(name,res,verify),len(defs),len(unique),flush=True)
    timing(name,dict(wall_seconds=perf_counter()-tic),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');p.add_argument('--all-even',action='store_true');q=p.parse_args();main(q.verify,q.all_even)
