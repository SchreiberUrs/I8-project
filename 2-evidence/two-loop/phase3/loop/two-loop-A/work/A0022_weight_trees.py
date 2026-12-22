"""Stationary hard-wave data for higher perpendicular-weight angular testers."""
from itertools import product
from pathlib import Path
from subprocess import run
from time import perf_counter
import json,sys
from A0022_all_normal import B,canonical
from B19_torus_trees import group,hard,code,own,key
from A0022_flow import batch
from A0013_angular_transfer import controls
WORK=Path(__file__).resolve().parent
def cases(chart,d,level):
    word,initial=hard(chart,d);goal=(-2*level,)+(0,)*(d-1)
    for extra in range(1,6):
        for f in range(0,extra+1,2):
            for h in range(extra-f+1):
                c=extra-f-h;w=word+'H'*h+'C'*c+'S'*f
                P,Q,R=(group(k,m,d) for k,m in zip('HCS',(h,c,f)))
                for u,us in P.items():
                    for v,vs in Q.items():
                        t=tuple(i-j-k for i,j,k in zip(goal,u,v))
                        for x,y,z in product(us,vs,R.get(t,())):yield w,initial+x+y+z
def main():
    st=perf_counter();controls();d=int(sys.argv[1]);levels=tuple(map(int,sys.argv[2:])) or (4,6,8,10);jobs=[]
    for w in levels:
        for kind in ('mixed','form','metric'):
            jobs.extend((w,kind,word,q) for word,q in cases(kind,d,w))
    records=[];checks=0
    for lo in range(0,len(jobs),1000):
        controls();js=jobs[lo:lo+1000];txt=''.join(f'{w} {d} '+','.join(map(str,map(code,q)))+'\n' for lvl,chart,w,q in js)
        out=run([str(B/'B19TorusTrees.exe')],input=txt,text=True,capture_output=True,check=True,cwd=WORK.parent)
        for (lev,chart,w,q),line in zip(js,out.stdout.splitlines(),strict=True):
            freq={}
            for tok in line.split():
                k,v=map(int,tok.split('='));freq[f'{k//100},{k//10%10},{k%10}']=v
            assert freq[key(w)]==1
            if lo==0 and len(w)<=6 and checks<12:assert freq==own(w,q,d,chart);checks+=1
            records.append([lev,chart,w,q,freq])
    normals=sorted({canonical(w,[v[0] for v in q]) for lev,chart,w,q in jobs})
    counts=batch([(k,[w],'ward',True,0) for k,w in normals]) if d==1 else []
    print(json.dumps(dict(axes=d,levels=levels,patterns=len(records),independent_trees=checks,rows=records,
        normal_bare=[[k,w,v] for (k,w),v in zip(normals,counts)],seconds=perf_counter()-st),separators=(',',':')))
if __name__=='__main__':main()

