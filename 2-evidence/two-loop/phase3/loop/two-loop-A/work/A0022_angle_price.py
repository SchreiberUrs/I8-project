"""Stationary product forecasts for hard gravitino quartets over the measured graph tariff library."""
from collections import defaultdict
from functools import cache
from itertools import product
from subprocess import run
from pathlib import Path
from time import perf_counter
import json,sys
import numpy as np
from A0013_angular_transfer import controls
from A0022_all_normal import B,canonical,merges
from A0022_price import price_phase
from A0022_flow import batch
from A0019_primitive_price import load
from B19_torus_trees import group,code,key,addv,weights,parts,parent,hard
from B19_mergers import permitted
ROOT=Path(__file__).resolve().parent
def own(word,q,hard):
    n=len(word);d=len(q[0]);T={};res=defaultdict(int);full=(1<<n)-1
    for m in range(1,full+1):
        ix=[i for i in range(n) if m>>i&1]
        if len(ix)==1:T[m]=word[ix[0]];continue
        if len(ix)>n-2 and m!=full:T[m]=[];continue
        v=addv(*(q[i] for i in ix));allowed={s for s,a in weights(d).items() if v in a}
        if m<16:allowed&={s for s,a in weights(3).items() if addv(*(hard[i] for i in ix)) in a}
        t=set()
        for partition in parts(m):
            if len(partition)<2:continue
            for terms in product(*(T[i] for i in partition)):
                if m==full:res[key(terms)]+=1
                else:t.update(s for s in allowed if parent(''.join(terms)+s))
        T[m]=t
    return dict(res)
@cache
def soft(d,level):
    a,b=divmod(level,100);goal=(-2*a,-2*b)+(0,)*(d-2);items=[]
    for n in range(1,6):
        for f in range(0,n+1,2):
            for h in range(n-f+1):
                c=n-f-h;P,Q,R=(group(s,k,d) for s,k in zip('HCS',(h,c,f)))
                for u,us in P.items():
                    for v,vs in Q.items():
                        t=tuple(a-b-c for a,b,c in zip(goal,u,v))
                        items.extend(('H'*h+'C'*c+'S'*f,x+y+z) for x,y,z in product(us,vs,R.get(t,())))
    return items
def cases(row,d,levels):
    w=row['word'];q=tuple(tuple(i[:d]) for i in row['weights'])
    for lv in levels:
        for sw,sq in soft(d,lv):yield lv,w+sw,q+sq
def source():
    return {k:{'word':hard(k,3)[0],'weights':hard(k,3)[1]} for k in ('metric','form','mixed')}
@cache
def okay(s,v):return bool(permitted(s,np.array(v,dtype=int)))
def runprice(d,kinds,levels):
    te=perf_counter();P=price_phase();old=load('A0021-price-pooled');U=old['units'];z={};m={}
    for nm,tab in [('all-normal-outer',z),('weight-trees-1',z),('all-normal-merge',m),('boost-one-merger',m)]:
        v=load('A0022-'+nm);rs=v['normal_bare'] if 'weight-' in nm else v['rows'];tab.update({(k,tuple(a)):b for k,a,b in rs})
    g=load('A0012-grouped-price')['grouped_rate'];fits=json.loads((B/'B19-final-price.json').read_bytes())['models']['angular,supplied']['fitted']
    indices={2:[2,3,4],3:[0,1]}[d];cand=[];tests=0;charts=source();K=sorted(U);num={k:str(max(4,2*((sum(map(int,k.split(',')))+1)//2))) for k in U}
    def unit(j,o,r):
        f=P[r][num[j]];return o[0]*f['physical']+o[1]*f['FP']+o[2]*g[num[j]]
    rates=[{k:min(U[k]['seconds'],unit(k,U[k]['orbits'],r)) for k in K} for r in range(5)]
    for name in kinds:
        ij=charts[name];hard=tuple(map(tuple,ij['weights']));H=','.join(map(str,map(code,hard)));ceiling={};vals=list(cases(ij,d,levels))
        ba={r:{k:max(0.,rates[r][k[0]]-unit(k[0],v,r)) for k,v in m.items()} for r in indices}
        for lo in range(0,len(vals),1600):
            controls();qs=vals[lo:lo+1600];f=''.join(w+' '+str(d)+' '+','.join(map(str,map(code,q)))+' '+H+'\n' for lv,w,q in qs)
            p=run([str(ROOT/'A0022FermionTrees.exe')],input=f,capture_output=True,text=True,cwd=ROOT.parent,check=True)
            for local,((lv,w,q),line) in enumerate(zip(qs,p.stdout.splitlines(),strict=True)):
                hist={}
                for pair in line.split():
                    j,count=map(int,pair.split('='));hist[f'{j//100},{j//10%10},{j%10}']=count
                k,vs=canonical(w,[x[0] for x in q]);assert hist[k]==1
                if len(w)<=6 and local==0:assert hist==own(w,q,hard);tests+=1
                good=[]
                if len(w)>=7:
                    for i,j,s,ks,x in merges(w,tuple(u[0] for u in q)):
                        if j<4 and not okay(s,addv(hard[i],hard[j])):continue
                        if okay(s,addv(q[i],q[j])):good.append((ks,x))
                for r in indices:
                    col={j:z*rates[r][j] for j,z in hist.items()};col[k]=min(rates[r][k],unit(k,z[k,vs],r))
                    for ss in good:col[ss[0]]-=ba[r][ss]
                    assert min(col.values())>-0.001
                    for nm in ('angular','direct'):
                        cs={a:c for a,c in col.items() if nm=='direct' or a not in fits};sc=sum(cs.values());tag=lv,r,nm
                        if not tag in ceiling or ceiling[tag]['per_row']<sc:
                            ceiling[tag]=dict(model=nm,chart=name,word=w,rank=r+3,boost=lv,per_row=sc,outer=k,weights=q,
                                index=lo+local,largest=sorted(cs.items(),key=lambda x:-x[1])[:3],bare_orbits=z[k,vs])
        cand.extend(ceiling.values())
    print(json.dumps(dict(charts=kinds,axes=d,levels=levels,independent_trees=tests,rows=cand,seconds=perf_counter()-te),indent=2))
if __name__=='__main__':
    controls()
    runprice(int(sys.argv[1]),sys.argv[2].split('-'),tuple(map(int,sys.argv[3:])) or (202,402,404,602,604,606,802,804,1002))
