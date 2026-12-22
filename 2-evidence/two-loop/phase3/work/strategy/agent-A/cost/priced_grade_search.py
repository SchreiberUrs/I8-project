"""Find grade prefixes at real seed tariffs and test individual Cauchy components."""
from collections import Counter
from functools import cache
from hashlib import sha256
from math import factorial,prod
from pathlib import Path
from time import perf_counter,process_time
import argparse,json
from all_ward_menus import costs,shapes,COST,check_stop,read,BothMenus,dimension
from ward_histogram_capacity import kostka

@cache
def count_grade(sh,h,mode):
    if mode=='root':
        label=(8,)+tuple(8-x for x in reversed(sh));per=h[:-1]
    else:
        label=(8,8)+sh;per=h
    label=tuple(a for a in label if a);weights=tuple(sorted((t for t in h if t),reverse=True))
    assert sum(label)==sum(weights)
    if len(label)>len(weights) or any(sum(weights[:j])>sum(label[:j]) for j in range(1,len(label)+1)):return 0
    orbit=factorial(len(per))//prod(factorial(x) for x in Counter(per).values())
    d=dimension(sh)
    if orbit>=d:return d
    return min(d,orbit*kostka(label,tuple(reversed(weights))))

def floor(seq,sh,mode):
    lim=dimension(sh);n=0
    for p,h in seq:
        n+=count_grade(sh,h,mode)
        if n>=lim:return p
    raise ValueError((mode,sh))

def main():
    parser=argparse.ArgumentParser();parser.add_argument('cmd',choices=['floors','probe']);parser.add_argument('w',type=int)
    parser.add_argument('r',type=int);parser.add_argument('--profile',default='restricted-ward-profiles')
    parser.add_argument('--ceiling',type=float,default=0.);parser.add_argument('--mode',choices=('root','nine6','nine9','distinct','four52','four43','four422','four3222'),default='root')
    parser.add_argument('--min-dim',type=int,default=0);parser.add_argument('--max-dim',type=int,default=50000)
    parser.add_argument('--only');parser.add_argument('--seconds',type=int,default=150)
    parser.add_argument('--mix',type=int,default=7);parser.add_argument('--extra',type=int,default=5);parser.add_argument('--p',type=int,default=65521)
    parser.add_argument('--seed',type=int,default=439);parser.add_argument('--failfast',action='store_true')
    parser.add_argument('--avoid',action='store_true',help='Skip components already full below this ceiling on either grade model')
    z=parser.parse_args();w,r=z.w,z.r;st=perf_counter();cpu=process_time();m=BothMenus()
    f=COST/(z.profile+'.json');pr=read(f);nine,root=costs(m,pr['effective_prices']);allsh=shapes(w)
    seq={m:sorted((p[r-3],h) for (ww,h),p in ds.items() if ww==w) for m,ds in [('root',root),('nine',nine)]}
    if z.cmd=='floors':
        cells=[]
        for s in allsh:
            check_stop();rp=floor(seq['root'],s,'root');np=floor(seq['nine'],s,'nine')
            cells.append((s,dimension(s),rp,np))
        mix=max((min(a,b),s) for s,d,a,b in cells)
        out=dict(w=w,r=r,profile=z.profile,raw_floor=max(b for s,d,a,b in cells),rooted_floor=max(a for s,d,a,b in cells),
                 mixed_separate_screen=mix,cells=cells,cpu_s=process_time()-cpu)
        check_stop();(COST/f'grade-floor-{z.profile}-w{w}-r{r}.json').write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
        print(w,r,'root',out['rooted_floor'],'nine',out['raw_floor'],'mixed',mix,'s',round(process_time()-cpu,2),flush=True);return
    assert z.ceiling>0
    mode='root' if z.mode=='root' else 'nine';hs=[h for p,h in seq[mode] if p<=z.ceiling];assert hs
    price=max(p for p,h in seq[mode] if p<=z.ceiling);signature=sha256(json.dumps(sorted(hs)).encode()).hexdigest()[:12]
    path=COST/f'mixed-grades-{z.mode}-w{w}-r{r}-{signature}-p{z.p}.json'
    out=read(path) if path.exists() else dict(mode=mode,method=z.mode,p=z.p,w=w,r=r,menu=hs,results={})
    cpu0=out.get('cpu_s',0.);out.update(profile=z.profile,price=price,profile_sha256=sha256(f.read_bytes()).hexdigest())
    start=perf_counter();done=set()
    if z.avoid:
        catalog=read(COST/('all-menus-'+z.profile+'.json'))
        row=next(x for x in catalog['rows'] if x['w']==w and x['r']==r)
        done={k for k,(p,_) in row['by_shape'].items() if p<=price}
        for cert in COST.glob('mixed-grades-*.json'):
            x=read(cert)
            if x['w']!=w:continue
            fees=root if x['mode']=='root' else nine
            if max(fees[w,tuple(h)][r-3] for h in x['menu'])<=price:
                done.update(k for k,v in x['results'].items() if v.get('total_rank',v.get('rank'))==v['dimension'])
    if z.mode=='root':from ward_split_histograms import probe as func
    elif z.mode=='nine6':from six_orbit_nine_grades import test as func
    elif z.mode=='distinct':from generic_nine_grades import test as func
    elif z.mode.startswith('four'):
        from functools import partial
        from four_ray_nine_grades import test as four_test
        group={'four52':(5,2,1,1),'four43':(4,3,1,1),'four422':(4,2,2,1),'four3222':(3,2,2,2)}[z.mode]
        func=partial(four_test,groups=group)
    else:from cyclic_nine_grades import test as func
    print('menu',len(hs),'cap',price,'already full',len(done),'startup',round(start-st,2),flush=True)
    for s in allsh:
        check_stop();key=','.join(map(str,s));d=dimension(s)
        if perf_counter()-start>=z.seconds:break
        if (z.only and z.only!=key) or not z.min_dim<=d<=z.max_dim or key in done:continue
        if out['results'].get(key,{}).get('total_rank',out['results'].get(key,{}).get('rank',-1))==d:continue
        if sum(count_grade(s,h,mode) for h in hs)<d:continue
        before=perf_counter()
        a=func(s,hs,z.p,z.mix,z.extra,z.seed) if mode=='root' else func(s,hs,z.p,z.seed,z.mix,z.extra)
        rank=a.get('total_rank',a.get('rank'))
        prev=out['results'].get(key,{})
        if rank>=prev.get('total_rank',prev.get('rank',0)):out['results'][key]=a
        out['cpu_s']=cpu0+process_time()-cpu;check_stop();path.write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
        print(key,rank,d,round(perf_counter()-before,2),flush=True)
        if z.failfast and rank<d:break
if __name__=='__main__':main()
