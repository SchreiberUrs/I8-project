"""Compare actual simultaneous endpoint/three-path feasibility with independent open-path ceilings."""
from itertools import islice
from pathlib import Path
from subprocess import run
from time import perf_counter
import json,sys
from A0022_all_normal import canonical
from A0022_flow import word
from A0013_angular_transfer import controls
from A0019_primitive_price import load
WORK=Path(__file__).resolve().parent
def evaluate(qs):
    data=''.join(str(i)+' '+w+' ward tight 0 '+','.join(map(str,q))+'\n' for i,(w,q) in enumerate(qs))
    p=run([str(WORK/'A0022Close.exe')],input=data,capture_output=True,text=True,cwd=WORK.parent)
    if p.returncode:raise RuntimeError(p.stderr+p.stdout[-500:])
    out=[]
    for j,ln in enumerate(p.stdout.splitlines()):
        i,*a=map(int,ln.split());assert i==j and len(a)==11;out.append(a)
    assert len(out)==len(qs);return out
def main():
    controls();st=perf_counter();ls=load('A0022-all-normal-outer')['rows']
    raw={(k,tuple(q)):z for k,q,z in ls};raw.update({(k,tuple(q)):v for k,q,v in load('A0022-weight-trees-1')['normal_bare']})
    ins=[];keys=set()
    if 'all' in sys.argv:keys=set(raw)
    else:
        for n in (5,6,7,8):keys.add(next(k for k in raw if len(k[1])==n))
        for fname in ('A0022-boost-reprice','A0022-price-joint1'):
            d=load(fname)
            vals=[v for key,v in d['best'].items() if key.endswith(',angular')] if 'best' in d else d['models']['angular']['ranks']
            from B19_mergers import separate
            for z in vals:
                w=separate(z['outer'],z['chart']);keys.add(canonical(w,[a[0] for a in z['weights']]))
    keys=sorted(keys,key=lambda k:(len(k[1]),k));qs=[(word(k),v) for k,v in keys]
    vals=evaluate(qs)
    for (k,w),v in zip(keys,vals):
        assert v[3:5]+[v[2]]==raw[k,w]
        ins.append(dict(hist=k,weights=w,closed_orbit_ceiling=v[:3],previous=raw[k,w],labeled_physical=[v[5],v[6]],labeled_FP=[v[7],v[8]],reachable_grid_states=v[9:]))
    print(json.dumps(dict(rows=ins,complete_graph_cases=len(ins),seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
