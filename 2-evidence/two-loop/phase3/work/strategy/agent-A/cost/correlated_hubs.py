"""Reconcile exact one-axis endpoint triples on the two bare cubic hubs; never charge a signed short bubble twice."""
from time import process_time
import argparse,json
from vector_ghost_counts import build_vector,kernel
from occupied_flow_prices import run,collaps
from price_root_profiles import COST,read,check_stop
from bench_b21_join import single_core

def build():
    ext,ref,local,prior,_=build_vector();code=prior.with_suffix('.cs').read_text();folder=COST/'correlated-hubs-pilot';folder.mkdir(exist_ok=True)
    def sub(a,b):
        nonlocal code
        assert code.count(a)==1,a
        code=code.replace(a,b)
    frag=(COST/'CorrelatedHubs.csfrag').read_text()
    sub('    static long[] FullyJoined(',frag+'\n    static long[] FullyJoined(')
    sub('Setup(weights);var P=Paths(0,3);var F=Paths(3,5);','Setup(weights);rels=new Dictionary<int,Dictionary<uint,long>[,]>();var P=Paths(0,3);var F=Paths(3,5);')
    sub('var p=FullyJoined(P,F,3,false);','''for(int s=0;s<5;s++){
            var table=Relations(s);
            for(int t=s<3?0:3;t<(s<3?3:5);t++)for(int m=0;m<N;m++){
                var hist=table[m,t];long v=hist==null?0:hist.Values.Sum();
                if(v!=(s<3?P[s][t][m]:F[s-3][t-3][m]))throw new Exception("path-word marginal identity");
            }
        }
        var p=FullyJoined(P,F,3,false);''')
    sub('po.Add(old,1);pr.Add(now,1);','''if(l==0 && r==0){
                         Counts dead=Correlate(p,q0,l,r,rest,fp,v0,v1,v2);
                         if(dead.c2>now.c2 || dead.c3>now.c3)throw new Exception("cell delta exceeds old");
                         now.c2-=dead.c2;now.c3-=dead.c3;
                     }
                     po.Add(old,1);pr.Add(now,1);''')
    return local,prior,kernel(folder,'Correlated',code)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('label');ap.add_argument('ids',type=int,nargs='*');ap.add_argument('--small',action='store_true')
    ap.add_argument('--all-masks',action='store_true');ap.add_argument('--cap',type=int,default=65);ap.add_argument('--each',type=int,default=18);z=ap.parse_args()
    assert z.label.isalnum() and 1<=z.each<=120 and 5<=z.cap<=400;single_core();check_stop();st=process_time();local,prior,exe=build();folder=exe.parent
    src=read(COST/'vector-ghost-pilot/cut-winners.json')['rows'];base={(r['id'],r['mask']):r for r in src}
    info={r['id']:r for r in read(COST/'exterior-flow-allexterior.json')['rows']};jobs=[];cpu=0.;out=[]
    if z.small:
        for w,q,off in [('HHHH',(-4,-4,4,4),5),('HCCSS',(4,-2,2,1,-3),1),('HHCCSS',(-4,4,-2,2,-3,3),3),
                        ('HHHCCSS',(-4,-4,4,-2,2,1,3),5),('HHHCSS',(-4,4,4,-2,-1,-1),6)]:
            rm=sum(((off>>j)&1)<<(len(w)-1-j) for j in range(len(w)))
            jobs.extend([(-1,2**len(w)-1,w,q,off),(-1,2**len(w)-1,w[::-1],q[::-1],rm)])
    selected=read(COST/'gauge-flow-cut-pilot/cut-winners.json')['rows']
    for i in z.ids:
        r=info[i];masks=[0] if not z.all_masks else sorted({s['mask'] for s in selected if s['id']==i})
        jobs.extend((i,m,r['word'],r['charges'],0) for m in masks)
    for i,m,w,q,off in jobs:
        check_stop();line=[f"0 {w} dressed_{m} tight {off} "+','.join(map(str,q))]
        try:
            very,t=run(exe,folder,'exact',line,z.each);cpu+=t
        except TimeoutError:
            print('per-case cap',i,m,'reserving',z.each+2,flush=True);cpu+=z.each+2
            if cpu>=z.cap:break
            continue
        prev,t=run(prior,folder,'prior',line,z.each+20);cpu+=t;before=prev[0];d=very[0]
        assert all(x>=y for x,y in zip(d,before)) and all(d[j]==before[j] for j in range(25) if j not in (2,3,14,15))
        if i==-1:
            if out and sum(r['id']==-1 for r in out)%2:
                assert out[-1]['joined_exclusions']==d and out[-1]['marginal_exclusions']==before
            row=dict(id=i,mask=m,word=w,joined_exclusions=d,marginal_exclusions=before)
        else:
            source=base[i,m];final=[x-y for x,y in zip(source['local'],d)]
            assert min(final)>=0 and all(x<=y for x,y in zip(final,source['after']))
            row=dict(id=i,mask=m,word=w,old=source['old'],after=final,joined_exclusions=d,marginal_exclusions=before)
        out.append(row);print(i,m,w,'additional orbits',collaps([x-y for x,y in zip(d,before)])[:2],'cpu',round(cpu,2),flush=True)
        check_stop();(folder/('cut-'+z.label+'.json')).write_text(json.dumps(dict(rows=out,native_cpu_s=cpu,python_cpu_s=process_time()-st),separators=(',',':'))+'\n','ascii')
        if cpu>=z.cap:break
if __name__=='__main__':main()
