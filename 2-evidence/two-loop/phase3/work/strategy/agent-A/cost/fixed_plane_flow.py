"""Strict spectator conservation with both loop vectors in momentum span plus the prescription plane."""
from collections import defaultdict
from itertools import product
from pathlib import Path
from time import process_time
import argparse,json,os,subprocess
from spectator_interval_flow import build as relaxed,intervals,line,execute,COST,A,check_stop,read,single_core
from price_root_profiles import ULTRA,phase_data

def build():
    folder=COST/'fixed-plane-flow-pilot';folder.mkdir(exist_ok=True);env=dict(os.environ,TEMP=str(folder),TMP=str(folder))
    base,_,_=relaxed();sources=[base.with_suffix('.cs'),A/'A0022Flow.cs'];exes=[]
    for src,tag in zip(sources,['Interval','Exact']):
        x=src.read_text(encoding='utf-8-sig')
        n='(x%2==0 && y%2==0 && z%2==0 && Math.Abs(x)+Math.Abs(y)+Math.Abs(z)<=2*d)'
        assert x.count(n)==1;x=x.replace(n,'(x%2==0 && y==0 && z==0 && Math.Abs(x)<=2*d)')
        dest=folder/(tag+'.cs');exe=folder/(tag+'.exe')
        if not exe.exists() or not dest.exists() or dest.read_text()!=x:
            dest.write_text(x,'utf-8');csc=Path(os.environ['SystemRoot'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
            subprocess.run([str(csc),'/nologo','/optimize+','/platform:x64','/out:'+str(exe),str(dest)],cwd=folder,env=env,check=True,timeout=40)
        exes.append(exe)
    return exes,env

def ext(word,q):
    l,h=intervals(word,q)
    return list(zip(l,h))
def norm(u):
    a=tuple(sorted(u));b=tuple(sorted((f,q,-hi,-lo) for f,q,lo,hi in u));return min(a,b)
def fee(cc):
    _,ph,g=phase_data()
    return [cc[0]*p['10']['physical']+cc[1]*p['10']['FP']+cc[2]*g['10'] for p in ph[:4]]
def main():
    ap=argparse.ArgumentParser();ap.add_argument('label');ap.add_argument('ids',nargs='+',type=int)
    ap.add_argument('--all',action='store_true');ap.add_argument('--two-axes',action='store_true');z=ap.parse_args()
    assert z.label.isalnum()
    check_stop();single_core();tic=process_time();(interval,exact),env=build()
    whole=read(ULTRA/'simplex-global-profile-price-02468.json')['rows'];out=[];total=0
    for i in z.ids:
        check_stop();w,k,q,old,b,comp=whole[i];word=''.join(s*n for s,n in zip('HCS',map(int,k.split(','))))
        space=ext(word,q);lo,hi=zip(*space);u,tm=execute(interval,env,[line(0,'dressed',word,q,(lo,hi))],40);total+=tm
        assert all(a<=b for a,b in zip(u[0],comp))
        trials={}
        for v in product(*(range(l,h+1,2) if z.all else ([0] if s!='S' else [-1,1]) for s,(l,h) in zip(word,space))):
            if sum(v):continue
            key=norm(tuple((s,t,a,a) for s,t,a in zip(word,q,v)))
            if key not in trials:trials[key]=v
        vals=list(trials.values());measured=[]
        for a in range(0,len(vals),32):
            check_stop();t=vals[a:a+32]
            res,tm=execute(exact,env,[line(j,'dressed',word,q,(v,)) for j,v in enumerate(t)],90);total+=tm
            for v,c in zip(t,res):
                assert all(x<=y for x,y in zip(c,u[0]));measured.append((v,c))
        assert measured
        # Simultaneously conserve two spare Cartans on matched minimal spin weights.
        # These are pilots only; a one-axis exhaustive family is independently labelled above.
        dbl=[]
        if z.two_axes:
            for v in vals[:3]:
                for t in vals[:3]:
                    o,tm=execute(exact,env,[line(0,'dressed',word,q,(v,t))],30);total+=tm
                    assert all(x<=y for x,y in zip(o[0],u[0]));dbl.append((v,t,o[0]))
        exmax=[max(fee(c)[r] for v,c in measured) for r in range(4)]
        rec=dict(id=i,word=word,charges=q,arbitrary_intervals=u[0],compiled=comp,one_axis_all=z.all,ordinary_cases=measured,
            two_spare_axes_samples=dbl,wide=fee(u[0]),sample_max=exmax,baseline=fee(comp))
        print(i,'exact orderings',len(measured),'baseline',round(fee(comp)[0]),'wide',round(rec['wide'][0]),'observed worst',round(exmax[0]),flush=True)
        out.append(rec)
    check_stop();(COST/f'fixed-plane-flow-{z.label}.json').write_text(json.dumps(dict(rows=out,native_cpu_s=total,python_cpu_s=process_time()-tic),
        separators=(',',':'))+'\n','ascii')
if __name__=='__main__':main()
