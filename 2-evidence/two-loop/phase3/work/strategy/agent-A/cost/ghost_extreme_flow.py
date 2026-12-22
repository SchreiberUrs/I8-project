"""Price derivative-free quantum spin-ghost insertions and extremal metric roots, with cubic path joins."""
from pathlib import Path
from time import process_time
from hashlib import sha256
import argparse,json,subprocess,os
from occupied_flow_prices import build,exterior,run,paired_count,collaps
from price_root_profiles import COST,ULTRA,read,check_stop
from bench_b21_join import single_core

def kernel(folder,name,code):
    src=folder/(name+'.cs');exe=folder/(name+'.exe')
    if not exe.exists() or not src.exists() or src.read_text()!=code:
        src.write_text(code,'ascii');csc=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
        subprocess.run([str(csc),'/nologo','/optimize+','/platform:x64','/out:'+str(exe),str(src)],cwd=folder,
                       env=dict(os.environ,TEMP=str(folder),TMP=str(folder)),check=True,timeout=35)
    return exe

def compileall(enhanced=False):
    old,_=build();ext,d=exterior(old);folder=COST/('gauge-flow-cut-pilot' if enhanced else 'ghost-extreme-cut-pilot');folder.mkdir(exist_ok=True)
    code=ext.with_suffix('.cs').read_text();needle='if(!Profile(a,b,c,m,h,nc,ns,v==raw,out d))return;'
    assert code.count(needle)==1
    # All momenta of classical roots, including composite off-shell roots, lie in the tangent subspace.
    code=code.replace(needle,needle+"""
        if(tight && c<0 && nc+ns==0 && h>=2 && a==b && (a==1 || a==2) && Math.Abs(q[m,0])==4*h)return;
        if(tight && a==4 && b==4){
            if(c<0)d=0;
            if(c==0 && (nc>0 || ns>0))d=0;
        }
""")
    needle='if(dg>=0 && Fits(total,0,0,dg))return true;'
    assert code.count(needle)==1
    code=code.replace(needle,"""bool gravityGauge=a==0 && b==0 && c<0 && Math.Abs(total)==4 && (x*total==-16 || y*total==-16);
        if(dg>=0 && Fits(total,0,0,dg) && !gravityGauge)return true;""")
    needle='if(ds<0 || !Fits(total,0,0,ds))return false;'
    assert code.count(needle)==1
    code=code.replace(needle,needle+"""
        if(a==2 && b==2 && c<0 && Math.Abs(total)==2 && (x*total==-6 || y*total==-6))return false;""")
    if enhanced:
        assert (COST/'normal-subprincipal.json').exists()
        def sub(a,b):
            nonlocal code
            assert code.count(a)==1,a
            code=code.replace(a,b)
        sub('int[] ceilings={-1,-1,-1,-1};','int[] ceilings={-1,-1,-1,-1,-1};')
        sub('for(int j=3;j>=0;j--)code=4*code','for(int j=4;j>=0;j--)code=4*code')
        sub('if(allC==3)category=2;',
            'if(a==0 && b==0 && c<0 && allC+allS==0)category=4; else if(allC==3)category=2;')
        sub('bool gravityGauge=a==0 && b==0 && c<0 && Math.Abs(total)==4 && (x*total==-16 || y*total==-16);',
            """int de=(code/256)%4-1;
        if(de>=0 && Fits(total,0,0,de)){
            bool longA=x*total<0,longB=y*total<0;
            if(Math.Abs(total)==4 ? !(longA||longB) : Math.Abs(total)==2 ? !(longA&&longB) : true)return true;
        }
        bool gravityGauge=false;""")
    ghost=kernel(folder,'GhostExtreme',code)
    a=code.index('    static long[] Calculate(');b=code.index('    static void Main()',a)
    joined=code[:a]+(COST/'ThreePathCut.csfrag').read_text()+code[b:]
    cut=kernel(folder,'GhostExtremeJoin',joined)
    return old,ext,ghost,cut,sha256(joined.encode()).hexdigest()

def main():
    ap=argparse.ArgumentParser();ap.add_argument('label');ap.add_argument('ids',type=int,nargs='*')
    ap.add_argument('--enhanced',action='store_true');ap.add_argument('--winners',action='store_true');ap.add_argument('--small',action='store_true')
    ap.add_argument('--cap',type=int,default=170);ap.add_argument('--nojoin',action='store_true');z=ap.parse_args()
    assert z.label.isalnum();single_core();check_stop();tic=process_time();old,ext,ghost,cut,sha=compileall(z.enhanced)
    folder=ghost.parent;archive=read(ULTRA/'simplex-global-profile-price-02468.json')['rows']
    prior={r['id']:r for r in read(COST/'exterior-flow-allexterior.json')['rows']};jobs=[]
    for i in z.ids:
        _,h,q,*_=archive[i];w=''.join(s*n for s,n in zip('HCS',map(int,h.split(','))))
        masks=sorted({0}|{v for ws in prior[i]['winners'] for v in ws if v>=0}) if z.winners else [0]
        jobs.extend((i,m,w,q,0) for m in masks)
    if z.small:
        for w,q,off in [('HHHH',(-4,-4,4,4),5),('HCCSS',(4,-2,2,1,-3),1),('HHCCSS',(-4,4,-2,2,-3,3),3),
                        ('HHHCCSS',(-4,-4,4,-2,2,1,3),5),('HHHCSS',(-4,4,4,-2,-1,-1),6)]:
            rev=sum(((off>>j)&1)<<(len(w)-1-j) for j in range(len(w)))
            jobs.extend([(-1,(1<<len(w))-1,w,q,off),(-1,(1<<len(w))-1,w[::-1],q[::-1],rev)])
    cpu=0.;out=[]
    for i,m,w,q,off in jobs:
        check_stop();lines=[f"0 {w} dressed_{m} tight {off} "+','.join(map(str,q))]
        orig,t=paired_count(ext,old,folder,'reference',lines,28);cpu+=t;v=orig[0]
        g,t=run(ghost,folder,'ghost',lines,30);cpu+=t;g=g[0]
        for k in (1,13,24):g[k]=v[k]
        assert all(0<=x<=y for x,y in zip(g,v))
        if z.nojoin:j=[0]*25
        else:
            j,t=run(cut,folder,'join',lines,max(24,z.cap-cpu));cpu+=t;j=j[0]
            assert j[1]==j[13]==j[24]==0 and all(0<=x<=y for x,y in zip(j,g))
        final=[a-b for a,b in zip(g,j)];delta=[a-b for a,b in zip(v,final)]
        rec=dict(id=i,mask=m,word=w,charges=q,off=off,old=v,after=final,delta=delta,local_delta=[a-b for a,b in zip(v,g)])
        if i==-1 and sum(r['id']==-1 for r in out)%2==1:
            assert out[-1]['old']==v and out[-1]['after']==final
        out.append(rec);print(i,m,w,collaps(rec['local_delta'])[:2],collaps(delta)[:2],'CPU',round(cpu,2),flush=True)
        check_stop();(folder/('cut-'+z.label+'.json')).write_text(json.dumps(dict(rows=out,native_cpu_s=cpu,
              python_cpu_s=process_time()-tic,source_sha256=sha),separators=(',',':'))+'\n','ascii')
        if cpu>=z.cap:break
if __name__=='__main__':main()
