"""Price each residual normal-occupation histogram on the two opposite-hard-metric dictionary."""
from simplex_expanded_price import *

ANCHORS=(('H4','H',4),('H0','H',0),('C2','C',2),('C0','C',0),('S3','S',3),('S1','S',1))

def main(fs,save):
    st=monotonic()
    comp=lookup('compiled').copy();bare=lookup('marginal').copy();coupons=lookup('coupons')
    for archive in ('number-two','number-extreme'):
        for w,k,q,bc,cc in load(TRACK/('A0022-'+archive+'.json'))['all_orbits']:
            bare[k,tuple(q)]=bc;comp[k,tuple(q)]=cc
    jobs=[]
    for f in (0,2,4,6,8):
        for w,k,nm,q in profiles(9,f):
            labels=[]
            for label,kind,c in ANCHORS:
                if f-(2 if kind=='S' else 0) not in fs:continue
                own=[v for spec,v in zip(nm,q) if spec==kind]
                if c not in own:continue
                own.remove(c)
                if -c not in own:continue
                residual=list(q);residual.remove(c);residual.remove(-c)
                hist=tuple(sorted(4-v for v in residual))
                assert sum(hist)==28+2*w
                labels.append((label,hist))
            if labels:jobs.append((w,k,nm,tuple(q),labels))
    missing_counts=[]
    for table,mode in ((comp,'dressed'),(bare,'ward')):
        missing=sorted({(k,q) for w,k,nm,q,hist in jobs if (k,q) not in table})
        for lo in range(0,len(missing),160):
            chunk=missing[lo:lo+160]
            rows=call('A0022Flow.exe',[f'{i} {word(k)} {mode} tight 0 '+','.join(map(str,q))+'\n' for i,(k,q) in enumerate(chunk)])
            for i,(row,key) in enumerate(zip(rows,chunk,strict=True)):
                ix,*v=map(int,row.split());assert ix==i and len(v)==3;table[key]=v
        missing_counts.append(len(missing))
        print(mode,'new',len(missing),'seconds',round(monotonic()-st,1),flush=True)
    par={r:params(r) for r in range(3,8)};caps={};counts=defaultdict(int)
    for lo in range(0,len(jobs),400):
        chunk=jobs[lo:lo+400]
        lines=[nm+' 1 '+','.join(str(code((v,))) for v in q)+' '+','.join(str(code((v,0,0))) for v in q[:4])+'\n' for w,k,nm,q,hist in chunk]
        for (w,k,nm,q,hist),line in zip(chunk,call('A0022FermionTrees.exe',lines),strict=True):
            trees={}
            for tok in line.split():
                j,n=map(int,tok.split('='));trees[f'{j//100},{j//10%10},{j%10}']=n
            assert trees[k]==1
            good=[(j,s) for _,__,___,j,s in merges(nm,q) if (j,s) in coupons]
            for r,(keys,unit,rate) in par.items():
                rt=dict(zip(keys,rate));sep=sum(n*rt[j] for j,n in trees.items())
                sep-=max(0.,rt[k]-unit(k,bare[k,q]))
                sep-=sum(max(0.,rt[j]-unit(j,coupons[j,s])) for j,s in good)
                cp=unit(k,comp[k,q])
                for label,hs in hist:
                    key=w,r,hs,label;v=(min(cp,sep),k,q)
                    if key not in caps or caps[key][0]<v[0]:caps[key]=v
                    counts[key]+=1
    from math import prod
    for (w,r,hs,label),count in counts.items():
        assert count==prod(1+hs.count(d) for d in (2,4,6)),(w,r,hs,label,count)
    result=dict(input_sha256=pins.copy(),fermion_numbers=fs,profile_count=len(jobs),new_counter_queries=missing_counts,
                rows=[[w,r,list(hist),v[0],v[1],list(v[2]),counts[w,r,hist,label],label] for (w,r,hist,label),v in sorted(caps.items())])
    for name in (Path(__file__).name,'simplex_expanded_price.py','simplex_lower_price.py'):
        result['input_sha256'][name]=sha256((ROOT/name).read_bytes()).hexdigest()
    if save:(ROOT/('simplex-adaptive-anchor-price-'+''.join(map(str,fs))+'.json')).write_text(json.dumps(result,separators=(',',':'))+'\n',encoding='ascii')
    print('profiles',len(jobs),'histograms',len(caps)//5,'seconds',round(monotonic()-st,1),flush=True)
if __name__=='__main__':main([int(x) for x in sys.argv[1].split(',')],'--save' in sys.argv)
