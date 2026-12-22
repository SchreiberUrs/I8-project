"""Screen the fermion-rich physical prices before a full two-Cartan inventory."""
from collections import Counter,defaultdict
from itertools import combinations,combinations_with_replacement,product
from time import perf_counter,process_time
import argparse,json
from spectator_interval_flow import execute,build,line,intervals,single_core,COST,A,check_stop,read
from refine_portfolio import BothMenus
from price_root_profiles import phase_data

def fee(counts,r):
    _,ps,g=phase_data()
    return counts[0]*ps[r-3]['10']['physical']+counts[1]*ps[r-3]['10']['FP']+counts[2]*g['10']

def signs(word,q):
    ix=[i for i,x in enumerate(word) if x=='S']
    vals=[]
    for plus in combinations(ix,len(ix)//2):
        row=tuple((1 if i in plus else -1) if f=='S' else 0 for i,f in enumerate(word))
        groups=defaultdict(list)
        for j in ix:groups[q[j]].append(row[j])
        key=tuple(sorted((v,tuple(sorted(a))) for v,a in groups.items()))
        neg=tuple(sorted((v,tuple(sorted(-t for t in a))) for v,a in groups.items()))
        if key>neg:continue
        vals.append((key,row))
    return sorted(dict(vals).values())

def main():
    ap=argparse.ArgumentParser();ap.add_argument('cmd',choices=('survey','sample'))
    ap.add_argument('w',type=int);ap.add_argument('r',type=int);ap.add_argument('cap',type=float)
    ap.add_argument('--n',type=int,default=4);ap.add_argument('--ids')
    z=ap.parse_args();check_stop();single_core();m=BothMenus();eff=read(COST/'seeded-ward-profiles.json')['effective_prices']
    choices=defaultdict(list)
    for i,word in enumerate(m.word):
        s=word.count('S')
        if s<2 or sum(m.q[i])!=-2*z.w:continue
        o=eff[i][z.r-3];cp=m.compiled[i][z.r-3]
        if o<=z.cap:continue
        choices[s].append((i,cp,o))
    for s,vals in sorted(choices.items()):
        vals.sort(key=lambda a:(a[1],a[2],a[0]));print('S',s,'unresolved',len(vals),'compiled low',round(vals[0][1]),'near',sum(cp<=1.15*z.cap for i,cp,o in vals),'first',vals[:2],flush=True)
    if z.cmd=='survey':return
    if z.ids:ids=list(map(int,z.ids.split(',')))
    else:ids=[v[0] for n,vs in sorted(choices.items()) for v in vs[:z.n]]
    archive=read(A.parent.parent.parent/'work'/'theorist-ultra'/'simplex-global-profile-price-02468.json')['rows']
    exe,env,dig=build();native=A/'A0022Flow.exe';out=[];cpu=0.;st=perf_counter()
    for i in ids:
        check_stop();word=m.word[i];q=m.q[i];lo,hi=intervals(word,q);rows=signs(word,q)
        ls=[line(k,'dressed',word,q,(s,)) for k,s in enumerate(rows)]
        c,t=execute(native,env,ls,150);cpu+=t
        for cc in c:assert all(a<=b for a,b in zip(cc,archive[i][5]))
        exact=[fee(row,z.r) for row in c];bounds=[]
        for k,s in enumerate(rows):
            l=[v if f=='S' else lo[j] for j,(f,v) in enumerate(zip(word,s))]
            h=[v if f=='S' else hi[j] for j,(f,v) in enumerate(zip(word,s))]
            bounds.append(line(k,'dressed',word,q,(l,h)))
        wide,t=execute(exe,env,bounds,150);cpu+=t
        assert all(all(a<=b<=d for a,b,d in zip(aa,bb,archive[i][5])) for aa,bb in zip(c,wide))
        result=dict(id=i,word=word,q=q,one_axis=m.compiled[i][z.r-3],old=eff[i][z.r-3],
                    signs=rows,exact=c,relaxed=wide,exact_min=min(exact),exact_max=max(exact),
                    relaxed_min=min(fee(cc,z.r) for cc in wide),relaxed_max=max(fee(cc,z.r) for cc in wide))
        out.append(result);print(i,word,'patterns',len(rows),'one',round(result['one_axis']),'exact range',round(min(exact)),round(max(exact)),'relaxed max',round(result['relaxed_max']),flush=True)
    tag='-'.join(str(i) for i in ids)
    d=dict(w=z.w,r=z.r,cap=z.cap,rows=out,native_cpu_s=cpu,elapsed_s=perf_counter()-st,source_sha256=dig)
    check_stop();(COST/f'spectator-sign-w{z.w}-r{z.r}-{tag}.json').write_text(json.dumps(d,separators=(',',':'))+'\n','ascii')
if __name__=='__main__':main()
