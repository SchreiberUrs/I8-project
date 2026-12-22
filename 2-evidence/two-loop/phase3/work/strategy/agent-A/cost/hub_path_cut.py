"""Count witnessed impossible lower graph orbits with a coherent path between the two cubic hubs."""
from hashlib import sha256
from pathlib import Path
from time import process_time
import argparse,json,os,subprocess
from occupied_flow_prices import build,exterior,run,paired_count,collaps
from price_root_profiles import COST,ULTRA,read,check_stop
from bench_b21_join import single_core
def compilecut(allpaths=False,band=False):
    ex,_=build();complete,digest=exterior(ex);folder=COST/('endpoint-band-cut-pilot' if band else 'three-path-cut-pilot' if allpaths else 'hub-path-cut-pilot');folder.mkdir(exist_ok=True)
    src=folder/'HubPathCut.cs';exe=folder/'HubPathCut.exe';original=complete.with_suffix('.cs').read_text()
    a=original.index('    static long[] Calculate(');b=original.index('    static void Main()',a)
    fragment=(COST/('ThreePathCut.csfrag' if allpaths or band else 'HubPathCut.csfrag')).read_text()
    if band:fragment=fragment[:fragment.index('    static long[] FullyJoined')]+(COST/'EndpointBand.csfrag').read_text()
    code=original[:a]+fragment+original[b:];sha=sha256(code.encode()).hexdigest()
    if not exe.exists() or not src.exists() or src.read_text()!=code:
        src.write_text(code,'ascii');compiler=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
        subprocess.run([str(compiler),'/nologo','/optimize+','/platform:x64','/out:'+str(exe),str(src)],cwd=folder,
                       env=dict(os.environ,TEMP=str(folder),TMP=str(folder)),check=True,timeout=40)
    return ex,complete,exe,sha
def main():
    ap=argparse.ArgumentParser();ap.add_argument('label');ap.add_argument('ids',type=int,nargs='*')
    ap.add_argument('--winners',action='store_true');ap.add_argument('--small',action='store_true');ap.add_argument('--all-paths',action='store_true');ap.add_argument('--band',action='store_true');ap.add_argument('--cap',type=int,default=150)
    z=ap.parse_args();assert z.label.isalnum();single_core();check_stop();tic=process_time()
    old,ext,cut,sha=compilecut(z.all_paths,z.band);folder=cut.parent;prior=read(COST/'exterior-flow-allexterior.json')['rows']
    rows={u['id']:u for u in prior};archive=read(ULTRA/'simplex-global-profile-price-02468.json')['rows'];jobs=[]
    for i in z.ids:
        w,h,q,pr,b,c=archive[i];word=''.join(s*n for s,n in zip('HCS',map(int,h.split(','))))
        masks=[0] if not z.winners else sorted({0}|{v for row in rows[i]['winners'] for v in row if v>=0})
        for m in masks:jobs.append((i,m,word,tuple(q)))
    if z.small:
        from itertools import permutations
        for w,q in [('HHHH',(-4,-4,4,4)),('HCCSS',(4,-2,2,1,-3)),('HHCCSS',(-4,4,-2,2,-3,3)),
                    ('HHHCCSS',(-4,-4,4,-2,2,1,3)),('HHHCSS',(-4,4,4,-2,-1,-1))]:
            for perm in (tuple(range(len(w))),tuple(reversed(range(len(w))))):
                jobs.append((-1,(1<<len(w))-1,''.join(w[i] for i in perm),tuple(q[i] for i in perm)))
    cpu=0;stats=[];path=folder/('cut-'+z.label+'.json')
    for j,(i,m,word,q) in enumerate(jobs):
        check_stop();lines=[f"0 {word} dressed_{m} tight 0 "+','.join(map(str,q))]
        ref,used=paired_count(ext,old,folder,'reference',lines,25);cpu+=used
        delta,used=run(cut,folder,'cut',lines,max(20,z.cap-cpu));cpu+=used
        v=ref[0];d=delta[0];assert all(0<=a<=b for a,b in zip(d,v)) and d[1]==d[13]==d[24]==0
        new=[a-b for a,b in zip(v,d)];row=dict(id=i,mask=m,word=word,charges=q,old=v,delta=d,after=new)
        stats.append(row);print(i,m,word,'physical and ghost orbit exclusions',collaps(d)[:2],'CPU',round(cpu,2),flush=True)
        if z.small and i==-1 and len(stats)>=2 and stats[-2]['id']==-1 and stats[-2]['word']==word[::-1]:
            assert stats[-2]['old']==v
            # The fixed distinguished line is invariant under external relabelling. The marked-lowest-label portfolio can improve differently.
        check_stop();path.write_text(json.dumps(dict(rows=stats,native_cpu_s=cpu,python_cpu_s=process_time()-tic,sha=sha))+'\n','ascii')
        if cpu>=z.cap:break
if __name__=='__main__':main()
