"""Transport each verified strict product so its ordinary target normal kills several soft three-forms."""
from functools import cache
from itertools import product,combinations
from fractions import Fraction as Q
from random import Random
from time import process_time
import json,sys
from paired_normal_support import COST,ULTRA,PAT,RHO,read,check_stop,primitive,small,normalize,basis,annihilator,rowdot
from one_center_upper import centered,vertices,fmatrix,A,U,ELL,primitive
from projected_poles import unit,add,mul,det,transpose,inverse,mat,image,dot
from bench_b21_join import single_core

def main():
    single_core();check_stop();sys.set_int_max_str_digits(0);st=process_time()
    src='block-priced-upper-pencil-0.json';rule=read(COST/src);old=centered()['old'][4];h0=vertices(old);P0=fmatrix(old['center'])
    total=tuple(sum(n*q for n,q in zip(PAT,col)) for col in zip(*h0));qs=[q for q in product(*(range(v+1) for v in PAT)) if any(q) and q!=tuple(PAT)]
    parts=[tuple(sum(n*u for n,u in zip(q,col)) for col in zip(*h0)) for q in qs];hs0=[small(v) for v in h0];a0=small(A)
    used=[];indices={};terms=[];softbase=softnew=0;chosen=[]
    @cache
    def transport(v):
        if v==a0:return [[Q(k) for k in r] for r in unit],old
        if any(normalize(tuple(s))==v for s in hs0):return None
        cols=next(([total,v,x,y] for x,y in combinations(unit,2) if det(transpose([total,v,x,y]))),None)
        if cols is None:return None
        B=transpose(cols);I=inverse(B);rng=Random(27281)
        for _ in range(35):
            x,y=[tuple(rng.randrange(-5,6) for k in range(4)) for j in range(2)]
            C=transpose([total,A,x,y]);d=det(C)
            if not d:continue
            S=mat(transpose([total,A,x,mul(y,det(B)/Q(d))]),I);assert det(S)==1 and image(S,v)==tuple(A) and image(S,total)==total
            vs=[image(S,h) for h in h0];ss=[dot(ELL,h) for h in vs];base0=[add(h,mul(U,-z)) for h,z in zip(vs,ss)]
            if not all(any(t for t in h[1:]) for h in base0):continue
            if not any(det(transpose([U,*u])) for u in combinations(base0,3)):continue
            masses=[dot(r,image(S,p)) for r in RHO for p in parts]
            if not all(masses):continue
            T=mat(S,P0);show=lambda v:[[str(q) for q in r] for r in v]
            c=dict(center=show(T),centered_frequencies=show(vs),rank_three_frequencies=show(base0),normal_components=list(map(str,ss)),
              color_pair=[0,0],checked_masses=len(masses),min_abs_mass=str(min(map(abs,masses))),anchor_in_parent_coordinates=list(map(str,v)))
            return S,c
        return None
    for term in rule['terms']:
        check_stop();bs=[tuple(int(s,16) for s in b) for b in term['physical']];ds=[annihilator(h,b) for h,b in zip(hs0,bs)]
        opts={a0,*bs}
        for h,b in zip(hs0,bs):
            for t in (-2,-1,1,2):opts.add(normalize(tuple(x+t*y for x,y in zip(h,b))))
        for i,d in enumerate(ds):
            for e in ds[i+1:]:opts.update(basis(list(d)+list(e)))
        def alive(v):return sum(n for n,d in zip(PAT,ds) if any(rowdot(q,v) for q in d))
        cand=sorted(((alive(v),max(abs(q).bit_length() for q in v),v) for v in opts if max(abs(q).bit_length() for q in v)<=160))
        choice=next((v for n,k,v in cand if transport(v) is not None),a0);S,c=transport(choice);sc=Q(*(int(s,16) for s in term['multiplier']))
        new=[]
        for n,b in zip(PAT,bs):
            p,q=primitive(image(S,b));sc*=q**n;new.append([hex(v) for v in p])
        if choice not in indices:indices[choice]=len(used);used.append(c)
        terms.append(dict(site=indices[choice],physical=new,multiplier=[hex(sc.numerator),hex(sc.denominator)]))
        oldlive,newlive=alive(a0),alive(choice);assert newlive<=oldlive;softbase+=oldlive;softnew+=newlive
        chosen.append([oldlive,newlive])
    out=dict(source=src,center=old,centers=used,terms=terms,denominator=rule['denominator'],auxiliary=rule['auxiliary'],soft_order_comparisons=chosen,
        old_soft_total=softbase,new_soft_total=softnew,cpu_s=process_time()-st)
    check_stop();(COST/'anchored-upper-pencil.json').write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
    print('strict products',len(terms),'distinct anchored centers',len(used),'soft orders',softbase,softnew,'CPU',round(out['cpu_s'],2),flush=True)
if __name__=='__main__':main()
