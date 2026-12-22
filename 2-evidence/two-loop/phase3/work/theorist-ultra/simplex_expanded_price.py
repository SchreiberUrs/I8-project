"""Compile the new fixed-pair parity portfolios on actual charge profiles; archives are read-only."""
from simplex_lower_price import *
from A0022_number_price import profiles
from A0022_chart_prices import lookup
from A0022_all_normal import merges
from A0022_flow import word
from B19_torus_trees import code
from subprocess import run as subprocess_run
from time import monotonic
def call(exe,lines):
    p=subprocess_run([str(TRACK/exe)],cwd=ROOT,input=''.join(lines),capture_output=True,text=True,check=True)
    return p.stdout.splitlines()
def main(save):
    st=monotonic();old=load(TRACK/'A0022-number-select.json');ref=old['results']['direct'];prior=defaultdict(list)
    for (n,f,w,r,chart,tag),v in old['per_chart']:
        if tag=='direct':prior[n,w,r].append((v[0],chart,f,v[1],v[2]))
    comp=lookup('compiled').copy();bare=lookup('marginal').copy();coupons=lookup('coupons')
    for k0 in ('number-two','number-extreme'):
        for w,k,q,bc,cc in load(TRACK/('A0022-'+k0+'.json'))['all_orbits']:bare[k,tuple(q)]=bc;comp[k,tuple(q)]=cc
    jobs=[];counts=defaultdict(int)
    for f in ((2,8) if '--mixed' in sys.argv else (0,2,6,8)):
        for w,k,nm,q in profiles(9,f):
            h,c,ff=map(int,k.split(','));p=[q[:h],q[h:h+c],q[h+c:],q[h+c:]];cands=[]
            for j,(typ,a) in enumerate((('H',4),('C',2),('S',3),('x',1))):
                if (j<2 and f not in (0,6)) or (j>=2 and f not in (2,8)):continue
                if a in p[j] and -a in p[j]:cands.append(typ)
            if '--mixed' in sys.argv:
                cands=[f'H{sg:+d}S' for sg in (1,-1) if sg*4 in p[0] and -sg*3 in p[2]]
            if cands:jobs.append((w,k,nm,tuple(q),cands))
    print('profiles',len(jobs),'elapsed',round(monotonic()-st,1),flush=True)
    for table,mode in ((comp,'dressed'),(bare,'ward')):
        missing=sorted({(k,q) for w,k,nm,q,_ in jobs if (k,q) not in table})
        for lo in range(0,len(missing),160):
            zz=missing[lo:lo+160];rr=call('A0022Flow.exe',[f'{i} {word(k)} {mode} tight 0 '+','.join(map(str,q))+'\n' for i,(k,q) in enumerate(zz)])
            for i,(row,key) in enumerate(zip(rr,zz,strict=True)):
                ix,*v=map(int,row.split());assert ix==i and len(v)==3;table[key]=v
        print(mode,'new',len(missing),'elapsed',round(monotonic()-st,1),flush=True)
    par={r:params(r) for r in range(3,8)};caps={}
    for lo in range(0,len(jobs),400):
        zz=jobs[lo:lo+400]
        lines=[nm+' 1 '+','.join(str(code((v,))) for v in q)+' '+','.join(str(code((v,0,0))) for v in q[:4])+'\n' for w,k,nm,q,cand in zz]
        for (w,k,nm,q,cand),line in zip(zz,call('A0022FermionTrees.exe',lines),strict=True):
            trees={}
            for tok in line.split():
                j,n=map(int,tok.split('='));trees[f'{j//100},{j//10%10},{j%10}']=n
            assert trees[k]==1
            good=[(j,s) for _,__,___,j,s in merges(nm,q) if (j,s) in coupons]
            for r,(keys,unit,rate) in par.items():
                rt=dict(zip(keys,rate));d=sum(n*rt[j] for j,n in trees.items());d-=max(0.,rt[k]-unit(k,bare[k,q]))
                d-=sum(max(0.,rt[j]-unit(j,coupons[j,s])) for j,s in good);cp=unit(k,comp[k,q])
                for a in cand:
                    key=w,r,nm.count('S'),a;v=(min(d,cp),'fixed-'+a,nm.count('S'),k,q)
                    if key not in caps or v[0]>caps[key][0]:caps[key]=v
                    counts[key]+=1
    if '--mixed' in sys.argv:
        import ast
        for key,v in load(ROOT/'simplex-expanded-price.json')['per_charge_caps'].items():
            w,r,f,a=ast.literal_eval(key);prior[9,w,r].append(tuple(v))
    for (w,r,f,a),v in caps.items():prior[9,w,r].append(v)
    F=load(TRACK/'A0022-fixed-parity.json')['arities'];new=0;cells=[]
    for row in ref['allocations']:
        w,r,t=row['boost'],row['rank'],row['second'];sub=[]
        for rank in range(3,r+1):
            best=[]
            for n in range(4,10):
                if prior[n,w,rank]:best.append(min(prior[n,w,rank]))
                elif w>min(2*(n-int(f))+1.5*int(f) for f in F[str(n)]['fixed_particle_patterns']):best.append((0,'empty',0,'',[]))
                else:break
            if len(best)==6:sub.append(max(best))
        v=max(sub) if len(sub)==r-2 else (1e99,'unknown');p=min(row['per_row'],v[0]) if not t else row['per_row'];new+=row['rows']*p
        cells.append(dict(rank=r,boost=w,second=t,rows=row['rows'],previous=row['per_row'],new=p,offer=v,saved=row['rows']*(row['per_row']-p)))
    up=load(ROOT/'five-three-merger-species.json')['upper_seconds'];z=dict(input_sha256=pins,profiles=len(jobs),per_charge_caps={str(k):v for k,v in caps.items()},profile_counts={str(k):v for k,v in counts.items()},cells=cells,previous_lower=ref['lower'],new_lower=new,periods=ref['periods'],upper_graph=up,complete_seconds=up+new+ref['periods'])
    if save:(ROOT/('simplex-mixed-price.json' if '--mixed' in sys.argv else 'simplex-expanded-price.json')).write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print('lower',new,'saved',ref['lower']-new,'total',z['complete_seconds'],'seconds',round(monotonic()-st,1),flush=True)
if __name__=='__main__':main('--save' in sys.argv)


