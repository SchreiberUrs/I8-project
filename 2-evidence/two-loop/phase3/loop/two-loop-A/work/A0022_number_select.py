"""Price the two fixed complementary hard polarizations and prescribed-fermion-number Ward charts."""
from collections import Counter,defaultdict
from time import perf_counter
from subprocess import run
import json,sys
from A0013_angular_transfer import controls
from A0022_chart_prices import params,D,lookup
from A0022_flow import word
from A0022_all_normal import merges
from A0022_hybrid import VARIANTS,result
from B19_torus_trees import code
from pathlib import Path
ROOT=Path(__file__).resolve().parent
def anchors(k,q):
    h,c,f=map(int,k.split(','));H,C,S=q[:h],q[h:h+c],q[h+c:]
    return ['unrestricted']+['hard_'+tag for tag,s,a in [('H',H,4),('C',C,2),('S',S,3),('x',S,1)] if a in s and -a in s]
def calculate(stems,screen=None):
    controls();st=perf_counter();raw={};cases={};covers=Counter()
    for stem in stems:
        for w,k,x,bc,cc in D(stem)['all_orbits']:
            q=tuple(x);key=w,k,q
            if key in raw:assert raw[key]==(bc,cc)
            raw[key]=(bc,cc)
    fitted=lookup('fitted');mr=lookup('coupons');par=[params(r) for r in range(3,8)]
    stats=defaultdict(list);jobs=sorted(raw);nc=0
    F=D('fixed-parity')['arities'];T=D('two-fixed')['schedules'];extra={}
    if screen:
        for a,k,q,ba,co in D(screen)['cases']:extra[a,k,tuple(q)]=(ba,co)
    for lo in range(0,len(jobs),500):
        controls();group=jobs[lo:lo+500]
        def fmt(k,q):
            a=','.join(str(code((v,))) for v in q);h=','.join(str(code((v,0,0))) for v in q[:4])
            return word(k)+' 1 '+a+' '+h+'\n'
        p=run([str(ROOT/'A0022FermionTrees.exe')],input=''.join(fmt(k,q) for w,k,q in group),capture_output=True,text=True,check=True,cwd=ROOT.parent)
        for (w,k,q),line in zip(group,p.stdout.splitlines(),strict=True):
            bc,cc=raw[w,k,q];nm=word(k);f=nm.count('S');n=len(nm);cs={}
            for x in line.split():
                j,v=map(int,x.split('='));cs[f'{j//100},{j//10%10},{j%10}']=v
            assert cs[k]==1;nc+=sum(cs.values());good=[(j,s) for _,__,___,j,s in merges(nm,q) if (j,s) in mr] if n>=7 else []
            for a in anchors(k,q):
                if a=='unrestricted':
                    if str(f) not in F[str(n)]['fixed_particle_patterns']:continue
                elif str(f) not in T[str(n)]['hard_gravitini' if a in ('hard_S','hard_x') else 'hard_bosons']:continue
                covers[n,f,w,a]+=1
                for r,(keys,unit,rate) in enumerate(par,3):
                    rt=dict(zip(keys,rate));col={j:v*rt[j] for j,v in cs.items()};bx,cx=extra.get((a,k,q),(bc,cc))
                    col[k]=min(rt[k],unit(k,bx))
                    for j,s in good:col[j]-=max(0.,rt[j]-unit(j,mr[j,s]))
                    assert min(col.values())>=-.001
                    d=sum(col.values());ag=sum(v for z,v in col.items() if z not in fitted);cp=unit(k,cx)
                    for tag,(model,coef,add,do) in VARIANTS.items():
                        old=ag if model=='angular' else d;v=min(old,cp*coef+add) if do else old
                        sig=(n,f,w,r,a,tag);u=cases.get(sig)
                        if u is None or v>u[0]:cases[sig]=[v,k,q,cp,old,bx,cx]
                        if tag in ('angular','angular_only') and n>=8 and a!='unrestricted':stats[sig].append((v,k,q))
    dat=D('hybrid-extended');comp=D('compiler-price')['compiled_portfolio'];angles=[v for d in (2,3) for v in D('angle-price-'+str(d))['rows'] if v['model']=='direct']
    results={};ceils=[];new={}
    for tag,(nm,mult,ad,use) in VARIANTS.items():
        opts={}
        for v in dat['chart_portfolio']:
            if v['variant']==tag:
                key=v['rank'],v['level'],0
                if key not in opts or v['per_row']<opts[key]['per_row']:opts[key]=v
        for v in angles:
            w,t=divmod(v['boost'],100);key=v['rank'],w,t
            if key not in opts or opts[key]['per_row']>v['per_row']:opts[key]=dict(v,source='tilted separate')
        if use:
            for v in comp:
                key=v['rank'],v['boost'],v['second']
                if v['second'] and key in opts and mult*v['per_row']+ad<opts[key]['per_row']:opts[key]=dict(v,per_row=mult*v['per_row']+ad,source='tilted compiled')
        for (r,w,t) in list(opts):
            best={};available=set((n,f,a) for n,f,ww,rr,a,tag0 in cases if ww==w and rr==r and tag0==tag)
            for n in range(4,10):
                possible=[(cases[n,f,w,r,a,tag][0],f,a,cases[n,f,w,r,a,tag]) for nn,f,a in available if nn==n]
                if not possible:
                    # At this arity no allowed product in the unrestricted fixed-number chart has the requested charge.
                    # Establish emptiness from the maximum total charge, never from missing enumeration.
                    mincap=min((2*(n-f)+3*f/2 for f in map(int,F[str(n)]['fixed_particle_patterns'])),default=99)
                    if w>mincap:best[n]=[0.,0,'charge absent',None]
                    else:best=None;break
                else:best[n]=min(possible)
            if best is None:continue
            price,n=max((v[0],n) for n,v in best.items());fi,aa,v=best[n][1:]
            z=dict(rank=r,boost=w,second=t,per_row=price,outer=v[1] if v else '',chart=aa,source='fixed fermion numbers and hard pair',by_arity=best)
            ceils.append([tag,r,w,t,price,n,aa,fi])
            if price<opts[r,w,t]['per_row']:opts[r,w,t]=z
        charges=lookup('expanded_cap')[0];results[tag]=result(opts,charges['models']['supplied'] if nm=='angular' else charges['fully_direct'],tag)
    frontier=set()
    for (n,f,w,r,a,tag),ls in stats.items():
        for cost,k,q in sorted(ls,reverse=True)[:12]:frontier.add((a,k,q))
    return dict(inputs=stems,extra=screen,profiles=len(jobs),reconstructed_placements=nc,per_chart=[[list(k),v] for k,v in sorted(cases.items())],
        per_arity_envelopes=ceils,frontier=sorted(frontier),results=results,covered=[[list(k),v] for k,v in sorted(covers.items())],seconds=perf_counter()-st)
if __name__=='__main__':
    sc=sys.argv[1] if sys.argv[1]!='plain' else None
    print(json.dumps(calculate(sys.argv[2:],sc),separators=(',',':')))
