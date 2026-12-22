"""Cancel ambient actions at each sampled momentum by measuring two tangent split-normal planes; recover the contact at the target."""
from collections import Counter
from functools import cache
from itertools import product,combinations
from fractions import Fraction as Q
from time import process_time
from math import gcd,lcm
import argparse,json,sys
from linear_normal_pencil import COST,ULTRA,check_stop,read,A,RHO,dot,vertices
from single_site_tensor import PAT
from one_center_upper import centered,primitive,nsites,hc,pad
from charged_killing_born import upper_pull,rotmom,dot as lorentz
from mixed_nine_symbol import ivec
from bench_b21_join import single_core
from flint import fmpz as Z,fmpz_mat as M

def basis(rows):
    if not rows:return [tuple(int(i==j) for j in range(4)) for i in range(4)]
    n,d=M(rows).nullspace()
    return [normalize(tuple(int(n[i,j]) for i in range(4))) for j in range(d)]
def normalize(v):
    d=gcd(*v);assert d
    if next(x for x in v if x)<0:d=-d
    return tuple(x//d for x in v)
def idq(v):return tuple(Q(x) for x in v)
def small(q):return tuple(primitive(q)[0])
def annihilator(h,b):return basis([h,b])
def rowdot(a,b):return sum(x*y for x,y in zip(a,b))
def form_constraints(C):
    rows={}
    for m,k in C.items():
        for i in range(4):
            j=5+i
            if (m>>j)&1:
                r=rows.setdefault(m^(1<<j),[Q(0)]*4);r[i]+=(-1)**((m% (1<<j)).bit_count())*k
    return [small(v) for v in rows.values() if any(v)]

def main():
    ap=argparse.ArgumentParser();ap.add_argument('tag',choices=['minimum','old','hybrid','transport']);z=ap.parse_args()
    single_core();check_stop();sys.set_int_max_str_digits(0);st=process_time()
    src={'minimum':'linear-upper-pencil-minimum0.json','old':'block-priced-upper-pencil-0.json','hybrid':'hybrid-upper-ray-sparse-1009-0.json','transport':'anchored-upper-pencil.json'}[z.tag]
    rule=read(COST/src);c=rule.get('center',centered()['old'][4]);hs=[small(v) for v in vertices(c)];a=small(A)
    hard=read(ULTRA/'rank-three-angular-rule.json')['hard_pairs'];weak={};strong={};wf={}
    for j,ax in product(range(2),repeat=2):
        forms=[upper_pull({int(k):Q(v) for k,v in p.items()},tuple(-u for u in RHO[j])) for p in hard[j][ax]]
        assert all(not (k>>10) for p in forms for k in p)
        strong[j,ax],weak[j,ax]=forms
        assert not form_constraints(forms[0])
        wf[j,ax]=form_constraints(forms[1])
    from joint_upper_currents import pencil,choices
    mass=pencil(c);bad={q for x in choices(PAT,4) for q in mass(x)}
    # All proper one-charge masses must be regular at every actual reading, even for unused graph classes.
    allq=[x for x in product(*(range(n+1) for n in PAT)) if any(x) and x!=tuple(PAT)]
    subs=[tuple(sum(n*s[i] for n,s in zip(x,vertices(c))) for i in range(4)) for x in allq]
    bad={-dot(RHO[0],s)/dot(RHO[1],s) for s in subs};badsets=[bad,{1/v for v in bad}]
    if z.tag=='transport':
        allbad=set(bad)
        for cc in rule['centers']:
            vv=vertices(cc);pp=[tuple(sum(n*s[i] for n,s in zip(q,vv)) for i in range(4)) for q in allq]
            allbad.update(-dot(RHO[0],s)/dot(RHO[1],s) for s in pp)
        badsets=[allbad,{1/v for v in allbad}]
    dirs=[];counts=Counter();literals=0
    @cache
    def base(h,b):return annihilator(h,b)
    for term_id,t in enumerate(rule['terms']):
        check_stop()
        if z.tag=='transport':
            c=rule['centers'][t['site']];hs=[small(v) for v in vertices(c)]
        bs=[tuple(int(x,16) for x in v) for v in t['physical']];dims=[base(h,b) for h,b in zip(hs,bs)]
        assert all(len(x)==2 for x in dims)
        choices0=set(hs+bs+[a]);sets=[tuple(x) for x in dims]
        # Every pairwise blade intersection and each hard weak-form kernel is rational.
        for i,d in enumerate(sets):
            for e in sets[i+1:]:
                choices0.update(basis(list(d)+list(e)))
        def live(v,lines):return int(any(rowdot(x,v) for x in lines))
        def soft(v):return sum(n*live(v,d) for n,d in zip(PAT,dims))
        entry=[]
        for j,ax in product(range(2),repeat=2):
            W=wf[j,ax];ch=choices0.copy();ch.update(basis(W))
            for d in sets:ch.update(basis(list(d)+W))
            rho,sigma=RHO[j],RHO[1-j]
            ka=soft(a)+live(a,W)
            if not ka:entry.append(dict(nodes=0,K=0,L=0));continue
            rr=[]
            for v in ch:
                d1=rowdot(rho,v);d2=rowdot(sigma,v)
                if not d2 or d1==d2:continue
                rr.append((soft(v)+live(v,W),max(abs(x).bit_length() for x in v),v))
            assert rr;kb,_,b=min(rr);pole=-Q(rowdot(rho,b),rowdot(sigma,b))
            N=ka+kb if kb else 1;used=2*N if kb else 2
            entry.append(dict(K=ka,L=kb,control=[hex(x) for x in b],control_pole=str(pole),nodes=used))
            counts[ka,kb]+=1
            if term_id in (0,len(rule['terms'])//2,len(rule['terms'])-1):
                for v in (a,b):
                    pole0=-Q(rowdot(rho,v),rowdot(sigma,v));eta=tuple(x+pole0*y for x,y in zip(rho,sigma));iv=tuple(pad(v))
                    assert not ivec(iv,upper_pull(strong[j,ax],eta))
                    assert bool(ivec(iv,upper_pull(weak[j,ax],eta)))==bool(live(v,W))
                    for h,b0,d in zip(hs,bs,dims):
                        form=hc.form(h+(0,),b0+(0,));assert bool(ivec(iv,form))==bool(live(v,d));literals+=1
        dirs.append(entry)
    total=sum(v['nodes'] for r in dirs for v in r);out=dict(source=src,products=len(dirs),rows=dirs,nodes=total,
        class_counts={'/'.join(map(str,k)):n for k,n in counts.items()},literal_neutral_pole_contractions=literals,
        excluded_mass_roots=[[str(x) for x in sorted(badset)] for badset in badsets],ordinary_rate=None,cpu_s=process_time()-st)
    check_stop();(COST/f'paired-normal-support-{z.tag}.json').write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
    print(z.tag,'paired ordinary plane readings',total,'classes',counts,'literal',literals,'CPU',round(out['cpu_s'],2),flush=True)
if __name__=='__main__':main()
