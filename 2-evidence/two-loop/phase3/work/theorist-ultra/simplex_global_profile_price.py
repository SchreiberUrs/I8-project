"""Price each residual normal-occupation histogram on the two opposite-hard-metric dictionary."""
from simplex_expanded_price import *

def main(fs,save):
    st=monotonic()
    comp=lookup('compiled').copy();bare=lookup('marginal').copy();coupons=lookup('coupons')
    for archive in ('number-two','number-extreme'):
        for w,k,q,bc,cc in load(TRACK/('A0022-'+archive+'.json'))['all_orbits']:
            bare[k,tuple(q)]=bc;comp[k,tuple(q)]=cc
    jobs=[]
    for f in fs:
        for w,k,nm,q in profiles(9,f):
            jobs.append((w,k,nm,tuple(q),None))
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
                caps.setdefault((w,k,q),[]).append(min(cp,sep))
    result=dict(input_sha256=pins.copy(),fermion_numbers=fs,profile_count=len(jobs),new_counter_queries=missing_counts,
                rows=[[w,k,list(q),rates,bare[k,q],comp[k,q]] for (w,k,q),rates in sorted(caps.items())])
    for name in (Path(__file__).name,'simplex_expanded_price.py','simplex_lower_price.py'):
        result['input_sha256'][name]=sha256((ROOT/name).read_bytes()).hexdigest()
    if save:(ROOT/('simplex-global-profile-price-'+''.join(map(str,fs))+'.json')).write_text(json.dumps(result,separators=(',',':'))+'\n',encoding='ascii')
    print('profiles',len(jobs),'priced',len(caps),'seconds',round(monotonic()-st,1),flush=True)
if __name__=='__main__':main([int(x) for x in sys.argv[1].split(',')],'--save' in sys.argv)
