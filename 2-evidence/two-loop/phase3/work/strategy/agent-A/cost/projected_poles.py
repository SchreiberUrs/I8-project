"""Enumerate every collision type of two conserving recoil forms on the fixed harmonic momentum tuple."""
from collections import Counter
from functools import cache
from itertools import product,combinations
from math import gcd,prod
from time import process_time
import json
from single_site_tensor import FREQ,PAT,COST,check_stop
from one_center_upper import U,ELL,centered,fmatrix,nsites,vertices
from rank_three_quadratic_center import Q,TARGET,RHO,det,transpose,mat,image,inverse,dot
from bench_b21_join import single_core
H=tuple(sum(x*y[j] for x,y in zip(PAT,FREQ)) for j in range(4))
unit=[tuple(int(i==j) for j in range(4)) for i in range(4)]
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def mul(v,s):return tuple(s*x for x in v)
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def primitive(v):
    from math import lcm
    t=[Q(x) for x in v];d=lcm(*(a.denominator for a in t));z=[int(a*d) for a in t];g=gcd(*z)
    if not g:return (0,)*len(v)
    if next(x for x in z if x)<0:g=-g
    return tuple(a//g for a in z)
def proj(s):return primitive(tuple(H[-1]*s[i]-H[i]*s[-1] for i in range(3)))
def lift(v):return tuple(v)+(0,)
def sumh(q):return tuple(sum(m*h[i] for h,m in zip(FREQ,q)) for i in range(4))
def center(v,shift,separate=False):
    B0=[H,lift(v)];B=next(transpose(B0+[a,b]) for a,b in combinations(unit,2) if det(transpose(B0+[a,b])))
    inv=inverse(B);tgt=tuple(TARGET);X,Y=unit[0],unit[2]
    parts=[sumh(q) for q in product(*(range(n+1) for n in PAT)) if any(q) and tuple(q)!=tuple(PAT)]
    for k in sorted(range(-130,131) if separate else range(-12,40),key=lambda j:(abs(j),j)):
        x=add(add(X,mul(Y,k)),mul(tgt,shift));y=add(add(X,mul(Y,k+1)),mul(tgt,2-shift))
        A=transpose([tgt,U,x,y]);d=Q(det(B),det(A));T=mat(transpose([tgt,mul(U,d),x,y]),inv)
        h=[image(T,s) for s in FREQ];z=[dot(ELL,s) for s in h];p=[add(s,mul(U,-j)) for s,j in zip(h,z)]
        masses=[dot(r,image(T,s)) for r in RHO for s in parts]
        if not all(masses) or not all(any(a[2:]) for a in p):continue
        if separate and any(dot(RHO[0],image(T,s))==dot(RHO[1],image(T,s)) for s in parts):continue
        assert det(T)==1 and image(T,H)==tgt and all(not dot(ELL,a) for a in p)
        assert any(det(transpose([U,*cols])) for cols in combinations(p,3))
        show=lambda S:[[str(t) for t in a] for a in S]
        return dict(color_pair=[0,shift,k],center=show(T),centered_frequencies=show(h),rank_three_frequencies=show(p),
                    normal_components=list(map(str,z)),kernel_point=v,checked_masses=len(masses),min_abs_mass=str(min(map(abs,masses))))
    raise ValueError(('regular boost center',v,shift))

def main():
    check_stop();single_core();st=process_time();qs=sorted((q for q in product(*(range(n+1) for n in PAT)) if sum(q)<=4),key=lambda q:(sum(q),q))
    ix={q:i for i,q in enumerate(qs)};s=[proj(sumh(q)) for q in qs];rays=sorted(set(s[1:]));assert (0,0,0) not in rays
    rid={a:i for i,a in enumerate(rays)};pre=[[] for q in qs]
    for i,q in enumerate(qs):
        for k,a in enumerate(q):
            if a:pre[i].append(ix[q[:k]+(a-1,)+q[k+1:]])
    pairs=[(i,j) for i,a in enumerate(qs) for j,b in enumerate(qs) if sum(b)<=2 and all(x+y<=z for x,y,z in zip(a,b,PAT))]
    kinds=[-1]+[rid[u] for u in s[1:]]
    @cache
    def mass(R):
        v=[0]*len(qs)
        for i in range(1,len(v)):v[i]=int(kinds[i] in R)+max(v[j] for j in pre[i])
        return max(v[a]+v[b] for a,b in pairs)
    starts=[mass((i,)) for i in range(len(rays))];lines={}
    for i,j in combinations(range(len(rays)),2):
        line=primitive(cross(rays[i],rays[j]));lines.setdefault(line,set()).update([i,j])
    benefits={}
    for l,inds in lines.items():
        gain=sum(starts[i] for i in inds)-mass(tuple(sorted(inds)))
        assert gain>=0
        if gain:benefits[l]=gain
    L=list(benefits);bad=set(rays);base=sum(starts);hist=Counter();best=[]
    # Intersection with a different positive line dominates a generic point on either unless inadmissible.
    for i,l in enumerate(L):
        if i%20==0:check_stop()
        on={}
        for j,k in enumerate(L):
            if i==j:continue
            v0=cross(l,k);g=gcd(*v0)
            if next(x for x in v0 if x)<0:g=-g
            v=tuple(a//g for a in v0)
            if v in bad:continue
            if v not in on:on[v]=[benefits[l],i]
            d=on[v];d[0]+=benefits[k];d[1]=min(d[1],j)
        for v,(gain,first) in on.items():
            if first==i:
                hist[gain]+=1
                if not best or gain>=best[-1][0] or len(best)<20:
                    best.append((gain,v));best.sort(key=lambda r:(-r[0],r[1]));best=best[:20]
    assert best and best[0][0]>=max(benefits.values())
    controls=[]
    for c in centered()['old']:
        v=proj(image(inverse(fmatrix(c['center'])),U))
        gain=sum(b for l,b in benefits.items() if not dot(l,v))
        actual=nsites(c);assert actual==4*(20+base-gain)
        controls.append([actual,base-gain])
    candidates=[]
    for gain,v in best[:8]:
        c=center(v,2);assert nsites(c)==4*(20+base-gain);candidates.append(c)
    out=dict(total_h=H,nonempty_subtotals=len(qs)-1,distinct_rays=len(rays),collision_lines=len(lines),positive_lines=len(L),
             generic_degree=base,line_max_gain=max(benefits.values()),tested_admissible_intersections=sum(hist.values()),
             degree_histogram={base-g:n for g,n in hist.items()},minimum_degree=base-best[0][0],best=best,
             previous_site_controls=controls,centers=candidates,cpu_s=process_time()-st)
    check_stop();(COST/'projected-poles.json').write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
    print('rays and lines',len(rays),len(L),'generic',base,'best',out['minimum_degree'],'best elementary per product',
          4*(20+out['minimum_degree']),'intersections',sum(hist.values()),'CPU',round(out['cpu_s'],2),flush=True)
if __name__=='__main__':main()
