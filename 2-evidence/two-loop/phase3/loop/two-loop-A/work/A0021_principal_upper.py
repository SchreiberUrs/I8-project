"""A regular signed upper equal to a single chart's principal part on the full stationary jet."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import comb,isqrt,prod
from time import perf_counter
from hashlib import sha256
import json,sys
from A0021_pole_upper import pencil,weighted,tree,reading,evaluate,ell,U,W,X,ip
import A0021_ranktwo as pen
from A0021_pauli_volume import subs
from A0019_primitive_price import load
from A0013_angular_transfer import controls


K=6
def low_roots(roots):
    a=[Q(1)]+[Q(0)]*(K-1)
    for u in roots:a=[-u*a[j]+(a[j-1] if j else 0) for j in range(K)]
    return a
def quotient(b,a):
    z=[]
    for j in range(K):z.append((b[j]-sum(a[i]*z[j-i] for i in range(1,j+1)))/a[0])
    return z
def pole_weights(roots,nodes,target,scale):
    d=low_roots(roots);p=low_roots(nodes);v=quotient(p,d);res=[]
    for i,x in enumerate(nodes):
        a=quotient(v,[-x,Q(1)]+[Q(0)]*(K-2))
        lead=sum(a[j]*target**(j-K) for j in range(K))
        res.append(scale*x**K*prod(x-u for u in roots)*lead/prod(x-y for y in nodes if x!=y))
    return res
def sqrtq(x):
    return x>0 and isqrt(x.numerator)**2==x.numerator and isqrt(x.denominator)**2==x.denominator
def main():
    controls();st=perf_counter();x,rp,point,_,_,target,scale=pencil(True)
    @cache
    def root(m):
        def val(z):return sum(pen.dot(point(z)[2],pen.H[i]) for i in range(8) if m>>i&1)
        a=val(0);b=val(1)-a;assert a and b
        return -a/b
    @cache
    def chain(m,u):
        if not m:return 0
        return int(root(m)==u)+max(chain(m^(1<<i),u) for i in range(8) if m>>i&1)
    @cache
    def poles(A,B):
        rs={root(s) for m in (A,B) for s in subs(m) if s}
        return tuple(sorted((u,chain(A,u)+chain(B,u)) for u in rs))
    profile={};allp=Counter();groups={};unique=set()
    for a in range(5):
        for b in range(3):
            if not a+b:continue
            cnt=Counter();reasons=Counter();degs=Counter()
            for A in range(256):
                if A.bit_count()!=a:continue
                for B in subs(255^A):
                    if B.bit_count()!=b:continue
                    rs=poles(A,B);unique.add(rs);D=sum(k for u,k in rs);degs[D]+=1
                    if all(k==1 and sqrtq(u) for u,k in rs):e=1+D;why='target plus one cleared first-chart value per pole'
                    else:e=K+D;why='regular first-chart polynomial interpolation'
                    cnt[e]+=1;reasons[why]+=1
                    for u,k in rs:allp[u]=max(allp[u],k)
            n=comb(8,a)*comb(8-a,b);assert sum(cnt.values())==n
            profile[f'{a},{b}']=dict(partitions=n,old=24*n,new=sum(e*v for e,v in cnt.items()),by_number=dict(sorted(cnt.items())),
                denominator_degrees=dict(sorted(degs.items())),by_reason=reasons)
    roots=[u for u,k in sorted(allp.items()) for _ in range(k)]
    N=2*K+len(roots);sites=[];mass_tests=0
    for i in range(2,300):
        z=Q(i*i);s,t,c=point(z)
        if not s or not t or z in allp:continue
        masses=[pen.dot(c,pen.add(*(pen.H[i] for i in range(8) if m>>i&1))) for m in range(1,255)]
        if not all(masses):continue
        G=pen.gram(c);det=ip(X,X,G)*ip(x,x,G)-ip(X,x,G)**2
        if not det:continue
        sites.append((z,s,t,det,min(map(abs,masses))));mass_tests+=2*len(masses)
        if len(sites)==N:break
    assert len(sites)==N and all(u not in [target,0] for u in allp)
    zs=[v[0] for v in sites];w=pole_weights(roots,zs,target,scale);tests=0
    for k in range(-K,K):
        assert weighted(w,[z**k for z in zs])==(scale*target**k if k<0 else 0);tests+=1
    for u,m in sorted(allp.items()):
        for k in range(1,m+1):assert not weighted(w,[1/(z-u)**k for z in zs]);tests+=1
    assert tests==N
    basis=[];rational_tests=0
    for rs in sorted(unique):
        ds=[u for u,k in rs for _ in range(k)];d=len(ds);D=lambda z:prod(z-u for u in ds)
        # Leading -K..d-1 before division by D. The second-chart numerator
        # is an ordinary polynomial through degree K+d-1 and has no pole at zero.
        samples=zs[:K+d];assert len(samples)==K+d
        a=quotient([1]+[Q(0)]*(K-1),low_roots(ds))
        direct=[scale*sum(a[j-i]*target**(j-K) for j in range(i,K)) if i<K else 0 for i in range(K+d)]
        weights_first=pole_weights(ds,samples,target,scale)
        assert all(weighted(weights_first,[z**(i-K)/D(z) for z in samples])==v for i,v in enumerate(direct))
        rational_tests+=len(direct)
        if all(k==1 and sqrtq(u) for u,k in rs):
            for i,v in enumerate(direct):
                got=scale*(target**(i-K)/D(target)-sum(u**(i-K)/((target-u)*prod(u-b for b in ds if b!=u)) for u in ds))
                assert got==v;rational_tests+=1
        basis.append([len(ds),len(samples)])
    ref=load('A0019-upper-tensor');ctl=load('A0021-pole-upper-short')['actual_nine_field_controls']
    mixed=0;top=[];direct=[[] for _ in ctl];onechart=[[] for _ in ctl]
    for z,s,t,det,mm in sites:
        controls();pair=[]
        for u in (X,x):
            for oa in range(8):
                raw,h=pen.site(ref['fixture'],oa,s,t,W);assert not any(pen.mixed(raw,h,u));mixed+=3
                if oa==ref['orientation_axis']:pair.append(evaluate(raw,raw[2](u),ref['ordered_operator']))
        top.append(pair[0]-pair[1])
        for j,h in enumerate(ctl):
            leg,fx,oa=h['merged'],h['fixture'],h['charged_orientation_axis'];sg=pen.H[8+oa//4][4]
            mu=2*sg*pen.dot(point(z)[2],pen.H[leg]);op=h['ordered_nine_field_tensor']
            # JSON stores an ordered list, just as the original contraction expects.
            a=reading(tree(fx,oa,leg,s,t,X),op)/mu;b=reading(tree(fx,oa,leg,s,t,x),op)/mu
            direct[j].append(a-b);onechart[j].append(a)
    topv=weighted(w,top);assert topv==Q(3,1408)
    actual=[]
    for h,y,one in zip(ctl,direct,onechart):
        j=h['merged'];sg=pen.H[8+h['charged_orientation_axis']//4][4];mu=2*sg*pen.dot(point(target)[2],pen.H[j])
        v=scale*(Q(h['original_cleared'])-Q(h['two_cleared_root_values'][0]))/mu
        assert v==weighted(w,y)==weighted(w,one) and v
        actual.append(dict(merged=j,fixture=h['fixture'],exact_two_value_result=str(v)))
    print(json.dumps(dict(interpretation='New normalized upper. The signed regular two-chart evaluation annihilates the whole second chart after the rational stationary currents are expanded. Its first-chart value is scale times the negative Laurent principal part at zero evaluated at the target.',
        target=str(target),scale=str(scale),normal_pole_bound=K,common_mass_poles={str(u):k for u,k in sorted(allp.items())},
        regular_chart_pairs=N,regular_rows=[[str(a) for a in [*v,t]] for v,t in zip(sites,w)],proper_one_charge_mass_tests=mass_tests,
        complete_mixed_grade_minus_two_tests=mixed,common_dual_basis_tests=tests,partition_classes=len(unique),
        per_class_rational_moment_tests=rational_tests,actual_nine_field_controls=actual,leading_original=str(topv),
        new_weight_sha256=sha256('|'.join(map(str,w)).encode()).hexdigest(),partition_price=profile,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

