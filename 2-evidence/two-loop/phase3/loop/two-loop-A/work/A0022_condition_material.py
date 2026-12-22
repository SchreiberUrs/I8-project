"""Apply the complete differentiated hard-form Hessian to actual leading rows and enumerate singleton-cut coverage."""
from pathlib import Path
from time import perf_counter
from subprocess import run
from collections import Counter
import json,sys
from A0022_price import axes_key
from A0022_all_normal import B
from A0019_primitive_price import load
from A0013_angular_transfer import controls
from B19_mergers import separate
WORK=Path(__file__).resolve().parent
def encode(source):
    lines=[]
    for d,ls in source.items():
        for sg,a,b,x,y in ls:
            ids=lambda v:','.join(map(str,list(v)+[0]*(3-len(v))))
            lines.append('@ '+':'.join([d,str(sg),str('HCSvw'.index(a)),str('HCSvw'.index(b)),ids(x),ids(y)]))
    return lines
def evaluate(cases):
    src=encode(load('A0022-flux-support')['marginal_support']);lines=[]
    for i,(w,weights,plus,minus,exc,mode) in enumerate(cases):
        opt='_'.join(map(str,(mode,plus,minus,exc)));ax=list(zip(*weights))
        lines.append(f'{i} {w} {opt} tight 0 '+' '.join(','.join(map(str,a)) for a in ax))
    controls();p=run([str(WORK/'A0022Condition.exe')],cwd=WORK.parent,input='\n'.join(src+lines)+'\n',capture_output=True,text=True)
    if p.returncode:raise RuntimeError(p.stderr+'\n'+p.stdout[-500:])
    out=[]
    for i,line in enumerate(p.stdout.splitlines()):
        ix,*r=map(int,line.split());assert i==ix and min(r)>=0;out.append(r)
    assert len(out)==len(cases);return out
def main():
    st=perf_counter();scope=sys.argv[1];source=sys.argv[2] if len(sys.argv)>2 else 'price-joint1';ref=load('A0022-'+source)
    jobs=[];keys=set()
    for rank,ch,cs in ref['run_candidate_sets']:
        if ch not in ('form','mixed'):continue
        for idx,k,score,weights in (cs[:4] if scope=='coverage' else cs):
            sig=(ch,k,tuple(map(tuple,weights)))
            if sig in keys:continue
            keys.add(sig);w=separate(k,ch);p=sum(1<<i for i,t in enumerate(w[:4]) if t=='C' and weights[i][0]>0)
            m=sum(1<<i for i,t in enumerate(w[:4]) if t=='C' and weights[i][0]<0)
            jobs.append((rank,ch,k,idx,w,weights,p,m))
    cases=[];out=[]
    for rank,ch,k,idx,w,ws,p,m in jobs:
        freq=[0,p,m,p|m] if scope=='coverage' else [0]
        for flag in freq:cases.append((w,ws,p,m,flag,'ward'))
        if scope=='coverage':cases.append((w,ws,0,0,0,'ward'))
    scans=iter(evaluate(cases))
    for rank,ch,k,idx,w,ws,p,m in jobs:
        z=next(scans);d=dict(rank=rank,chart=ch,hist=k,index=idx,weights=ws,orbits=z)
        if scope=='coverage':
            withoutP,withoutM,neither,base=(next(scans) for i in range(4))
            both=[a-b-c+e for a,b,c,e in zip(z,withoutP,withoutM,neither)]
            assert min(both)>=0 and all(a<=b for a,b in zip(z,base));d.update(with_both_signs_singleton=both,neither_sign_singleton=neither,unconstrained_Hessian_orbits=base)
        out.append(d)
    print(json.dumps(dict(mode=scope,source=source,actual_joint_automata=len(cases),rows=out,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
