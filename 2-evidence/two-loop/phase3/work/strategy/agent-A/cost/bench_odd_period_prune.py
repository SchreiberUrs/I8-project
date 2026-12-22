"""Compare period-aware numerator joins on genuine B21 signed rows, on one CPU."""
import argparse,gzip,hashlib,json,os,subprocess,time
from collections import defaultdict
from pathlib import Path
from price_root_profiles import COST,check_stop
from bench_b21_join import WORK,FILES,SOURCES,FILTER,SKIP,single_core,child_cpu

BUILD=COST/'b21-pruned-pilot'
def inventory():
    rows=[];by_c=defaultdict(list)
    for f in sorted((WORK/'B21-odd-metric').glob('v*.txt.gz')):
        for line in gzip.open(f,'rt'):
            z=line.split()
            if not z or z[0]!='s':continue
            v,m,l,field,nz,cyc,num,den=map(int,z[1:])
            if not num or field or not 40000<=cyc<=4000000:continue
            left=m if l==0 else 127^v^m;right=127^v^left
            row=[v,m,l,field];rows.append(row);by_c[l,right].append((cyc,row))
    return rows,by_c
def build(shared=False,scalar=False):
    BUILD.mkdir(exist_ok=True);old=(WORK/'B21OddMetric.cs').read_text(encoding='utf-8-sig')
    left=old.index('        using(var f=B21Mixed.Zipped(a[1]))')
    right=old.index('        for(int i=0;i<Sdim;i++){',left)
    main=old.index('    static int Main(string[] a)');helpers=(COST/'OddJoinMethods.cs').read_text()
    name='ScalarB21' if scalar else ('SharedB21' if shared else 'PeriodPrune')
    pr=(COST/(name+'Methods.csfrag')).read_text()
    full=old[:left]+FILTER+old[right:main]+SKIP+helpers[:helpers.index('    static void Bench(int[] item)')]+pr+'\n'+helpers[helpers.index('    static int Main(string[] a)'):]+'}\n'
    src=BUILD/(name+'Bench.cs');src.write_text(full,encoding='ascii')
    csc=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
    exe=BUILD/(name+'Bench.exe');env=dict(os.environ,TEMP=str(BUILD),TMP=str(BUILD))
    subprocess.run([str(csc),'/nologo','/optimize+','/platform:x64','/r:System.Numerics.dll','/main:B21OddMetric',
                    '/out:'+str(exe),*[str(WORK/n) for n in SOURCES],str(src)],cwd=COST,env=env,check=True,timeout=35)
    return exe,env
def run(label,items,shared=False,scalar=False):
    check_stop();single_core();st=time.perf_counter();exe,env=build(shared,scalar)
    data=json.loads((WORK/'B21-site.json').read_bytes());ps=data['momenta']
    momenta=[[sum(ps[j][i] for j in range(7) if m>>j&1) for i in range(11)] for m in range(128)]+ps[-2:]
    fp=BUILD/'mom.txt';fp.write_text('\n'.join(' '.join(map(str,row)) for row in momenta)+'\n',encoding='ascii')
    args=[str(exe),*[str(WORK/n) for n in FILES],str(fp),';'.join(','.join(map(str,z)) for z in items)]
    logfile=BUILD/('results-'+label+'.txt')
    with logfile.open('w',encoding='ascii') as log:
        proc=subprocess.Popen(args,cwd=COST,env=env,stdout=log,stderr=subprocess.STDOUT)
        try:
            while proc.poll() is None:
                check_stop()
                if time.perf_counter()-st>430 or child_cpu(proc)>390:raise TimeoutError('bounded benchmark')
                time.sleep(.4)
        finally:
            if proc.poll() is None:proc.kill();proc.wait()
        cpu=child_cpu(proc)
    lines=logfile.read_text().splitlines()
    if proc.returncode:raise ValueError('\n'.join(lines[-8:]))
    out=[]
    for line in lines:
        z=line.split()
        if not z or z[0]!=('SCALAR' if scalar else ('SHARED' if shared else 'PRUNE')):continue
        v,m,l,f,nz,cycles,num,den,n,active,need,rays,cells,rc,used=map(int,z[1:16])
        with gzip.open(WORK/'B21-odd-metric'/f'v{v:03}.txt.gz','rt') as a:
            prev=[t.split() for t in a if t.startswith(f's {v} {m} {l} {f} ')]
        assert len(prev)==1 and list(map(int,prev[0][1:]))==[v,m,l,f,nz,cycles,num,den]
        if scalar:
            stats=dict(right_mask=n,control_new_pairs=active,control_scalar_products=need,control_cache_hits=rays,
                control_left_terms=cells,control_live_left=rc,independent_projection_checks=used)
        elif shared:
            stats=dict(right_mask=n,new_right_pairs=active,right_pair_hits=need,new_routes=rays,route_hits=cells,
                new_combined_routes=rc,combined_route_hits=used)
        else:
            stats=dict(period_axes=n,nonzero_periods=active,active_nonzero_numerators=need,right_rays=rays,right_pairs=cells,
                right_cycles=rc,left_terms=used)
        out.append(dict(row=[v,m,l,f],nonzero_cartesian=nz,closed_cycles=cycles,integrated_num=str(num),integrated_den=str(den),
            **stats,wall_s=list(map(float,z[16:21])),cpu_s=list(map(float,z[21:26]))))
    assert sorted(tuple(r['row']) for r in out)==sorted(tuple(i) for i in items)
    obj=dict(rows=out,methods=['full direct','period-aware direct','period-aware right','period-aware both','period-aware proportional right'],
        all_retained_cartesian_and_signed_archive_agree=True,native_cpu_s=cpu,elapsed_s=time.perf_counter()-st,
        prep_s=float(next(l.split()[1] for l in lines if l.startswith('PREP '))))
    if scalar:
        obj['methods']=['full direct','cold right','period-first with memoized scalar','left-first with scalar period','factor outer left term']
        obj.pop('all_retained_cartesian_and_signed_archive_agree')
        obj['direct_and_cold_cartesian_agree']=True
        obj['all_scalar_methods_match_signed_archive_and_independent_probe']=True
    elif shared:
        obj['methods']=['full direct','cold right','shared right','shared right and index routes','shared right and routes with left reduction']
    obj['aggregate_wall_s']=[sum(r['wall_s'][j] for r in out) for j in range(5)]
    obj['aggregate_cpu_s']=[sum(r['cpu_s'][j] for r in out) for j in range(5)]
    prefix='b21-scalar-' if scalar else ('b21-shared-' if shared else 'b21-period-prune-')
    check_stop();(COST/(prefix+label+'.json')).write_text(json.dumps(obj,indent=2)+'\n','ascii')
    for r in out:print(r['row'],r['wall_s'],flush=True)
    print(obj['methods'],obj['aggregate_wall_s'],obj['aggregate_cpu_s'],flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('label');a.add_argument('ids',nargs='*');a.add_argument('--group');a.add_argument('--scalar',action='store_true');a.add_argument('--samples',type=int,default=10);z=a.parse_args();assert z.label.isalnum()
    if z.label=='inventory':
        _,by=inventory()
        for k,seq in sorted(by.items(),key=lambda x:-len(x[1]))[:12]:print(k,len(seq),sorted(seq)[len(seq)//2],flush=True)
    elif z.group:
        _,by=inventory();seq=sorted(by[tuple(map(int,z.group.split(',')))])
        n=min(len(seq),z.samples);assert n>=2
        cases=sorted(seq[round(i*(len(seq)-1)/(n-1))][1] for i in range(n))
        run(z.label,cases,True,z.scalar)
    else:
        cases=[list(map(int,s.split(','))) for s in z.ids]
        if not cases:cases=[[32,83,0,0],[33,76,0,0],[36,67,0,0],[64,28,1,0],[67,28,1,0],[127,0,1,0]]
        run(z.label,cases)
