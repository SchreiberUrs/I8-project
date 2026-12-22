"""Checked occupancy prices for the de Donder ghost at the eight active frozen-mask families."""
from pathlib import Path
from time import process_time
from hashlib import sha256
import argparse,json
from ghost_extreme_flow import compileall,kernel
from occupied_flow_prices import run,collaps
from price_root_profiles import COST,read,check_stop
from bench_b21_join import single_core

def build_vector(stationary=False):
    assert (COST/'vector-ghost-ward.json').is_file()
    _,ext,old,_,_=compileall(True);folder=COST/('stationary-ghost-pilot' if stationary else 'vector-ghost-pilot');folder.mkdir(exist_ok=True)
    code=old.with_suffix('.cs').read_text()
    def sub(a,b):
        nonlocal code
        assert code.count(a)==1,a
        code=code.replace(a,b)
    a='if(!Profile(a,b,c,m,h,nc,ns,v==raw,out d))return;'
    sub(a,a+'\n        if(tight && a==3 && b==3 && c<0)d=Math.Min(d,1);')
    a='code=4*code+ceilings[j]+1;return code!=0;'
    sub(a,'code=4*code+ceilings[j]+1;\n        if(code!=0 && tight && a==3 && b==3 && c<0 && pop[m]==1 && (m&off)==0 && raw==100)code|=1024; return code!=0;')
    a='int de=(code/256)%4-1;'
    sub(a,a+'''
        if(tight && a==3 && b==3){
            if((code&1024)!=0 && Math.Abs(total)==2 && x!=0 && y!=0)return false;
            if(c==0 && m==0 && Math.Abs(total)==4 && x*total<=0 && y*total<=0)return false;
        }''')
    if stationary:
        audit=read(COST/'stationary-gauge-control.json');assert not audit['nonzero_metric_conditions'] and sum(v for k,v in audit['metric'].items() if 'trace_compensation' in k)>0
        sub('if((code&1024)!=0 && Math.Abs(total)==2 && x!=0 && y!=0)return false;','if(c<0 && Math.Abs(total)==2 && x!=0 && y!=0)return false;')
    exe=kernel(folder,'VectorGhost',code);a=code.index('    static long[] Calculate(');b=code.index('    static void Main()',a)
    joined=code[:a]+(COST/'ThreePathCut.csfrag').read_text()+code[b:]
    return ext,old,exe,kernel(folder,'VectorGhostJoin',joined),sha256(code.encode()).hexdigest()

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--join',action='store_true');ap.add_argument('--stationary',action='store_true');z=ap.parse_args()
    single_core();check_stop();st=process_time();ext,old,exe,cut,digest=build_vector(z.stationary);folder=exe.parent;cpu=0.
    rows=read(COST/'exterior-flow-allexterior.json')['rows'];names={(r['word'],tuple(r['charges'])):r['id'] for r in rows}
    jobs=(ext.parent/'compiledallexterior.in').read_text().splitlines();vv=read(old.parent/'all-frozen-numeric.json')['values']
    base=read(COST/'gauge-flow-cut-pilot/cut-winners.json')['rows'];joins={(r['id'],r['mask']):r for r in base}
    path=folder/'cut-winners.json';prior=read(path)['rows'] if z.join else [];idx={(r['id'],r['mask']):r for r in prior}
    targets=[]
    for k,line in enumerate(jobs):
        j,w,s,t,off,q=line.split();assert int(j)==k;key=names[w,tuple(map(int,q.split(',')))],int(s.split('_')[1])
        if z.join and key not in joins:continue
        targets.append((k,key,line.split(' ',1)[1]))
    assert len(targets)==(len(joins) if z.join else 1080);out=[];ref=(ext.parent/'compiledallexterior.out').read_text().splitlines()
    baseline=(ext.parent/'standard-compiledallexterior.out').read_text().splitlines()
    for a in range(0,len(targets),6 if z.join else 65):
        check_stop();batch=targets[a:a+(6 if z.join else 65)];lines=[str(j)+' '+b[2] for j,b in enumerate(batch)]
        vals,t=run(cut if z.join else exe,folder,'join' if z.join else 'local',lines,110);cpu+=t
        for (k,key,_),v in zip(batch,vals):
            initial=list(map(int,ref[k].split()[1:]));hist=list(map(int,baseline[k].split()[1:]));previous=vv[k].copy()
            for j in (1,13,24):initial[j]=previous[j]=hist[j]
            if z.join:
                assert v[1]==v[13]==v[24]==0
                v=[x-y for x,y in zip(idx[key]['local'],v)];previous=joins[key]['after']
            else:
                for j in (1,13,24):v[j]=hist[j]
            assert all(0<=x<=y for x,y in zip(v,previous)),(key,v,previous)
            row=idx.get(key,dict(id=key[0],mask=key[1],old=initial));row['after']=v
            if not z.join:row['local']=v;row['before_local']=previous
            assert row['old']==initial;out.append(row)
    if z.join:
        assert len(idx)==1080
        info=read(path);info['joined_native_cpu_s']=cpu;info['joined_masks']=len(out);info['rows']=[idx[(r['id'],r['mask'])] for r in prior]
    else:info=dict(rows=out,native_cpu_s=cpu,source=digest)
    info['python_cpu_s']=process_time()-st
    changed=sum(r['before_local']!=r['local'] for r in info['rows']);ph=sum(collaps([a-b for a,b in zip(r['before_local'],r['local'])])[0] for r in info['rows'])
    assert ph==0
    if z.stationary:
        older=read(COST/'vector-ghost-pilot/cut-winners.json')['rows']
        assert all(a['id']==b['id'] and a['mask']==b['mask'] and all(x<=y for x,y in zip(a['local'],b['local'])) for a,b in zip(info['rows'],older))
    check_stop();path.write_text(json.dumps(info,separators=(',',':'))+'\n','ascii')
    print('frozen profiles',len(info['rows']),'strict local improvements',changed,'joined',info.get('joined_masks',0),'CPU',cpu,info['python_cpu_s'],flush=True)
if __name__=='__main__':main()
