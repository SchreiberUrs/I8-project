"""Six-dimensional all-leg-positive highest weight space, measured on the physical flags."""
from B9_trace_char import positive,sym,W,Q,fmpz_mat,sha256,json
from B9_trace_mixed import geometry
from itertools import product,combinations
from pathlib import Path
from random import Random
from collections import Counter
from math import prod
import subprocess,os

def candidates():
    r=Random(18891);out=[]
    while len(out)<42:
        ds=[2]*10
        for _ in range(5):ds[r.randrange(10)]+=1
        if max(ds)>6:continue
        edge=list(range(5))
        mult=[j for j in range(10) for _ in range(ds[j]-(j<5))]
        for _ in range(50):
            r.shuffle(mult)
            other=sorted(tuple(sorted(mult[j:j+4])) for j in range(0,20,4))
            if any(len(set(e))<4 for e in other):continue
            profiles=[tuple(k for k,s in enumerate([edge]+other) if j in s) for j in range(10)]
            if any(len(z)%2 and n>=2 for z,n in Counter(profiles).items()):continue
            if other not in out:out.append(other)
            break
    return out
def table(h):
    from itertools import permutations
    from B9_trace_char import sign
    vals=[0]*10000
    for t in combinations(range(10),4):
        v=int(fmpz_mat([h[i] for i in t]).det())
        for p in permutations(range(4)):
            a,b,c,d=[t[i] for i in p];vals[((a*10+b)*10+c)*10+d]=sign(p)*v
    return vals
def main():
    lam=(6,6,6,6,1)
    terms,total=positive(lam,10,2)
    assert sym(lam,10)==209 and terms==[29,34,11,0,0,0] and total==6
    folder=W/'B9-mixed-native';folder.mkdir(exist_ok=True)
    code=W/'B9TraceInterpolation.cs';exe=folder/'B9TraceInterpolation.exe'
    env=dict(os.environ,TMP=str(folder),TEMP=str(folder))
    if not exe.exists() or exe.stat().st_mtime<code.stat().st_mtime:
        cc=Path(os.environ['WINDIR'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
        subprocess.run([cc,'/nologo','/optimize+','/out:'+str(exe),str(code)],cwd=folder,env=env,check=True)
    graphs=candidates();p=folder/'B9-graphs.txt';tab=folder/'B9-quads.txt'
    p.write_text('\n'.join(' '.join(str(x) for e in g for x in e) for g in graphs)+'\n')
    h=[geometry(k) for k in (53,71)]
    tab.write_text('\n'.join(' '.join(map(str,table(s))) for s in h)+'\n')
    piv=[];echelon={};M=[];raw=[];det=1;prime=1009
    proc=subprocess.Popen([exe,tab,p],cwd=folder,env=env,stdout=subprocess.PIPE,text=True)
    try:
        for trial,line in enumerate(proc.stdout):
            v=list(map(int,line.split()));assert len(v)==20
            for j,s in enumerate(h):
                assert all(sum(row[a]*coeff for row,coeff in zip(s,v[j*10:]))==0 for a in range(4))
            col=[v[10*j+i]-v[10*j+9] for j in range(2) for i in range(4,9)]
            q=[w%prime for w in col]
            for a,b in echelon.items():
                f=q[a];q=[(x-f*y)%prime for x,y in zip(q,b)]
            idx=next((j for j,x in enumerate(q) if x),None)
            if idx is None:continue
            det=det*q[idx]%prime;echelon[idx]=[x*pow(q[idx],-1,prime)%prime for x in q]
            piv.append(trial);M.append(col);raw.append(v)
            print('rank',len(M),'trial',trial,'row',idx,'minor mod 1009',det,flush=True)
            if len(M)==6:break
    finally:
        if proc.poll() is None:proc.terminate()
        proc.wait()
    assert len(M)==6
    rows=list(echelon);H=fmpz_mat([[v[j] for j in rows] for v in M])
    assert int(H.det())%prime==det
    ref=W/'B9-trace-all.json';physical=json.loads(ref.read_bytes())['tables']
    for j,s in enumerate(physical):
        assert s['seed']==(53,71)[j]
        assert all(Q(x['mixed'])==Q(x['adjustment']) for x in s['data'])
        assert [(v['label'],v['pivot_choice']) for v in s['data'][:5]]==[(i,0) for i in range(5)]
    paths=[Path(__file__),W/'B9_trace_char.py',code,ref]
    doc=dict(shape=lam,plethysm=terms,dimension=total,unrestricted=209,seeds=[53,71],labels=[[j,9] for j in range(4,9)],
        trials=piv,graphs=[graphs[i] for i in piv],covectors=raw,matrix=M,pivot_rows=rows,det=str(H.det()),
        det_mod1009=det,inputs={f.name:sha256(f.read_bytes()).hexdigest() for f in paths})
    out=W/'B9-trace-interpolate.json';out.write_text(json.dumps(doc,separators=(',',':'))+'\n')
    print('sha256',sha256(out.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
