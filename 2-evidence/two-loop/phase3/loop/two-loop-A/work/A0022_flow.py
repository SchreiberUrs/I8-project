"""Count full physical, directed FP and combined bubble orbit words using independent labeled-subset automata."""
from pathlib import Path
from time import perf_counter
from subprocess import Popen,PIPE
import json,sys
from A0013_angular_transfer import controls
from A0019_primitive_price import load
ROOT=Path(__file__).resolve().parent
def word(k):return ''.join(s*m for s,m in zip('HCS',map(int,k.split(','))))
def batch(cases):
    controls();p=Popen([str(ROOT/'A0022Flow.exe')],cwd=ROOT.parent,stdin=PIPE,stdout=PIPE,stderr=PIPE,text=True)
    frames=''.join(' '.join([str(i),word(k),mode,'tight' if tight else 'open',str(off),*(','.join(map(str,xi)) for xi in axes)])+'\n' for i,(k,axes,mode,tight,off) in enumerate(cases))
    raw,err=p.communicate(frames)
    if p.returncode:raise RuntimeError(err+'\n'+raw[-500:])
    rows=[]
    for i,line in enumerate(raw.splitlines()):
        ix,*r=map(int,line.split());assert i==ix and len(r)==3 and min(r)>=0;rows.append(r)
    assert len(rows)==len(cases);return rows
def main():
    controls();st=perf_counter();kind=sys.argv[1] if len(sys.argv)>1 else 'check';cases=[];meta=[]
    if kind=='check':
        names=['A0021-mixed-screen','A0021-outer-supplement','A0022-ward-first','A0021-merger-screen']
        for f in names:
            for z in load(f)['rows']:
                cases.append((z['hist'],[z['weights']],'ward' if 'ward' in f else 'base','merger' not in f,0))
                meta.append((f,z['orbits']))
        results=batch(cases)
        for i,(r,(source,want)) in enumerate(zip(results,meta)):
            assert r==want,(i,source,r,want,cases[i])
    else:
        rows=load('A0021-mixed-trees')['rows']
        for i,(k,w,counts) in enumerate(rows):
            if kind=='nine' and len(w)!=9:continue
            if kind=='small' and len(w)>8:continue
            cases.append((k,[w],'ward',True,0));meta.append(i)
        results=batch(cases)
    print(json.dumps(dict(mode=kind,case_count=len(cases),rows=[[m,c,r] for m,c,r in zip(meta,cases,results)],seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

