"""Independent angular covariance and common-geometry checks for a single regular momentum site."""
from collections import Counter
from functools import cache
from fractions import Fraction as Q
from itertools import product
from math import prod
from random import Random
from time import perf_counter,process_time
import json,sys
sys.argv+=['--adapted','--balanced']
from one_center_upper import centered,fmatrix,fundamental,vertices,U,A,ELL,PAT,det,transpose,image,COST,ULTRA,read,check_stop,hc,wedge,pad,primitive
from bare_upper_geometry_replay import routes,geometry,moments,completion,residue,dot
# The archive chooses the centered boost in this script at import time.

from rank_three_angular_contact import Sample
from rank_three_angular_fields import at,charge,ivec,ADAPTED
assert ADAPTED
from rank_three_quadratic_center import RHO,TARGET
from fixed_harmonic_planes import H as FREQ
def lin(a,t,b):return tuple(v+t*w for v,w in zip(a,b))
def sp(x,y):return sum(v*w for v,w in zip(x,y))
def control(cen,rows):
    check_stop();T=fmatrix(cen['center']);hs=vertices(cen);high=0;checked=0;charges=Counter()
    strict=[tuple(map(int,h)) for h in FREQ];assert det(T)==1
    @cache
    def di(a,b,c,d):
        return det(transpose([a,b,c,d]))
    # Check all building blocks that form the labelled source and all merged-minus-endpoints binaries.
    for r in rows:
        uv=fundamental(r['plane'],*r['shears']);vs=[image(T,v) for v in uv];bb=[uv[int(bool(v))] for v in r['counts']]
        aa=[vs[int(bool(v))] for v in r['counts']]
        for rep in aa:high=max(high,*(abs(v).bit_length() for v in primitive(rep)[0]))
        for i,j in product(range(6),repeat=2):
            assert di(strict[i],bb[i],strict[j],bb[j])==di(hs[i],aa[i],hs[j],aa[j]);checked+=1
            for k in range(j+1,6):
                assert di(strict[i],bb[i],strict[j],strict[k])==di(hs[i],aa[i],hs[j],hs[k]);checked+=1
    mass=[sp(r,tuple(sum(n*x[j] for n,x in zip(q,hs)) for j in range(4))) for q in product(*(range(m+1) for m in PAT)) if any(q) and q!=PAT for r in RHO]
    assert min(map(abs,mass)) and tuple(sum(n*h[j] for h,n in zip(hs,PAT)) for j in range(4))==tuple(TARGET)
    return dict(determinant_comparisons=checked,mass_checks=len(mass),least_mass_pairing=str(min(map(abs,mass))),primitive_vector_bits=high)
def gauss(cen,rows,den):
    tic=perf_counter();hs=vertices(cen);T=fmatrix(cen['center']);sizes=[i for i,n in enumerate(PAT) for _ in range(n)]
    @cache
    def wave(i,b):
        h=pad(hs[i]);c=hc.form(h[:5],b+(0,));assert c and not ivec(h,c)
        return wedge(h,c)
    visited=[0,0];wall=[0.,0.];output=[]
    for p in (1009,65521):
        for rec in (0,1):
            check_stop();kb,ks,*_=at(Q(0),2*rec,0);ps=[pad(hs[i]) for i in sizes]+[kb,ks]
            assert not any(map(sum,zip(*ps))) and all(dot(k,k)==0 for k in ps)
            ps=[[residue(v,p) for v in k] for k in ps];hard=read(ULTRA/'rank-three-angular-rule.json')['hard_pairs'][rec][0]
            rng=Random(7331+rec);probes=[[{k:rng.randrange(1,p) for k in range(2048)} for _ in range(10)] for _ in range(4)]
            def val(f,j,L):return sum(residue(v,p)*probes[j][L][k] for k,v in f.items())%p
            @cache
            def vv(i,b,l,j):return val(wave(i,b),j,l)
            hards=[wedge(k,{int(m):Q(v) for m,v in f.items()}) for k,f in zip((kb,ks),hard)]
            coeff=[]
            for r in rows:
                uv=[image(T,v) for v in fundamental(r['plane'],*r['shears'])];q=int(r['numerator'])%p
                bb=[uv[int(bool(n))] for n in r['counts']]
                coeff.append([q*prod(vv(i,bb[i],l,j) for l,i in enumerate(sizes))*prod(val(f,j,8+k) for k,f in enumerate(hards))%p for j in range(4)])
            together=list(map(sum,zip(*coeff)));test=([i*i+1 for i in range(11)],[3*i+2 for i in range(11)])
            for rt,n in product(range(3),(12,13)):
                edges=routes(ps,n,rt);sch=[1+(i+3*rt)%11 for i in range(n)];start=perf_counter()
                actual=0
                for cc in coeff:
                    gg=geometry(edges,sch,p);v=moments(gg,test,p);actual+=sum(x*y for x,y in zip(cc,v))
                wall[0]+=perf_counter()-start;visited[0]+=len(coeff);start=perf_counter()
                gg=geometry(edges,sch,p);v=moments(gg,test,p);result=sum(x*y for x,y in zip(together,v))%p
                wall[1]+=perf_counter()-start;visited[1]+=1;completion(edges,sch,gg,p)
                assert result==actual%p;output.append([p,rec,rt,n,result*pow(4*den,-1,p)%p])
    assert visited==[5544,24] and sum(bool(q[-1]) for q in output)>=22
    return dict(geometry_calls=visited,wall_setup_s=wall,outputs=output,wall_all_s=perf_counter()-tic)
def angular(cen):
    hs=vertices(cen);sz=[i for i,n in enumerate(PAT) for _ in range(n)]
    # Use three linearly independent transverse colors. The pool allows coincidences at the two repeats.
    colors=[(1,0,0,0),(0,0,1,0),(0,2,0,3),(1,2,1,3),(1,-2,2,-3)]
    assert all(sp(ELL,v)==0 for v in colors)
    pre=[7,9,8,9,3,8,8,9];ds=[7,4];perm=[2,6,0,4,7,5,3,1]
    def geom(reps,j,t,p,cut):
        kb,ks,ca,cb,*_=at(Q(0),j,0);h0=[lin(h,sp(ELL,h)*(t-1),U) for h in hs]
        g=Sample.__new__(Sample);g.M={};g.p=p;g.s=0;g.K=[pad(h0[i]) for i in sz]+[kb,ks]
        g.ff=[wedge(h,hc.form(h[:5],b+(0,))) for h,b in zip(g.K,reps)]
        if cut:ha,hb=charge(ca),charge(cb)
        else:ha,hb=[ca,{}],[{},cb]
        g.hard=[[wedge(k,f) for f in pair] for k,pair in zip((kb,ks),(ha,hb))]
        return g.read(pre,ds,perm,'main')
    def coeff(vals,d,p):
        # Sample t at five units; after multiplication by t^(2-k) spectrum h=-2..2 becomes degree four.
        out=0
        for i,y in enumerate(vals,1):
            pol=[1];den=1
            for j in range(1,6):
                if i==j:continue
                pol=[(-j*x+(pol[k-1] if k else 0))%p for k,x in enumerate(pol)]+[pol[-1]];den=den*(i-j)%p
            out+=y*pol[d]*pow(den,-1,p)
        return out%p
    out=[];rng=Random(19347)
    for trial in range(28):
        check_stop();j=trial%4;pri=(1009,65521)[trial%2]
        cc=[rng.choice([U,*colors]) for _ in range(6)]
        # Require genuinely independent colors. The six frequencies carry the same repetition as in the actual rule.
        reps=[cc[i] for i in sz];k=sum(v!=U for v in reps)
        if k<2 or len(set(cc)-{U})<2:continue
        full=[geom(reps,j,t,pri,False)*pow(t,2-k,pri)%pri for t in range(1,6)]
        wanted=geom(reps,j,1,pri,True);actual=coeff(full,1,pri)
        assert actual==wanted,(trial,k,full,wanted,actual)
        out.append(dict(trial=trial,axis=j,k=k,prime=pri,other_weights=any(coeff(full,i,pri) for i in (0,2,3,4)),projected=wanted))
        if len(out)>=10 and sum(bool(u['projected']) for u in out)>=4:break
    return dict(rows=out,nonzero_projected=sum(bool(u['projected']) for u in out),nonzero_other_weights=sum(u['other_weights'] for u in out))
def main():
    check_stop();st=process_time();cen=centered()['old'][4];r=read(COST/'multi-upper-dual-7-24-uniform.json')['variants'][0];rows=r['support']
    result=dict(site=['old',4],algebra=control(cen,rows));print(result,flush=True)
    result['geometry']=gauss(cen,rows,int(r['denominator']));print('common moment controls',result['geometry']['geometry_calls'],flush=True)
    result['angular']=angular(cen);print('angular',result['angular'],flush=True)
    result['cpu_s']=process_time()-st;check_stop()
    (COST/'one-center-controls.json').write_text(json.dumps(result,separators=(',',':'))+'\n','ascii')
if __name__=='__main__':main()
