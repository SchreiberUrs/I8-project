"""Include the complete C self-energy identity in both price scenarios.
For each long C-to-C labelled background Hessian chain there are twelve
physical and six FP words, replaced by three scalar bubble reductions.
The same screened ten-field groups vanish even before integration.
"""
from A0012_ordinary_species import inverse,unpack
from pathlib import Path
from collections import defaultdict
import json
def main():
    r=Path(__file__).parent;load=lambda n:json.loads((r/('A0012-'+n+'.json')).read_bytes())
    raw=load('price');direct=load('direct-probe-counts');census=load('ordinary-species')['census'];gates=load('cancelled-top-words')['census']
    g=unpack(inverse('HCS','P')[1][1]);rates=raw['rates_by_even_bin']
    group_rates={k:load('reduced-bubble-period-'+str(k))['seconds'] for k in (4,6,8,10)}
    data={};top={}
    for k,gp in gates.items():
        old=raw['top'][k];p,f=old['numbers'];p0=gp['physical_all_axes'];f0=gp['FP_all_roles']
        assert p0<=p and f0<=f
        top[k]={'removed':[p0,f0],'retained':[p-p0,f-f0],'seconds':[(p-p0)*old['seconds'][0]/p,(f-f0)*old['seconds'][1]/f]}
    for label,probes in [('direct',direct['lower_queries']),('upper_lower',direct['upper_subleading_queries']),('tomography',load('plane-action-dims')['by_histogram'])]:
        counts=[0,0,0];secs=[0.,0.,0.];sectors={}
        for key,m in probes.items():
            h,c,s=map(int,key.split(','));n=h+c+s;bin=4 if n<=4 else 6 if n<=6 else 8 if n<=8 else 10
            tP,tF=rates[str(bin)];tG=group_rates[bin]
            for e,p,f in census.get(key,[]):
                fixed=g.get((h,c,s,e),0) if e>3 else 0
                nums=[p-12*fixed,6*f-6*fixed,3*fixed];assert min(nums)>=0
                q=sectors.setdefault((n,e),[0,0,0])
                for j,(num,rate) in enumerate(zip(nums,(tP,tF,tG))):q[j]+=m*num;counts[j]+=m*num;secs[j]+=m*num*rate
        data[label]=dict(counts=counts,seconds=secs,by_arity_edges={f'{n},{e}':v for (n,e),v in sorted(sectors.items())})
    tables={}
    for model,v in raw['tables'].items():
        scenario=model.split(',')[0];parts=v['seconds'].copy()
        parts['screened_top_quantum']=sum(sum(w['seconds']) for w in top.values())
        parts['lower_quantum']=sum(data[scenario]['seconds'])
        if scenario=='direct':parts['upper_subleading_quantum']=sum(data['upper_lower']['seconds'])
        total=sum(parts.values());tables[model]=dict(seconds=parts,total_worker_seconds=total,ideal_1000_seconds=total/1000)
    print(json.dumps(dict(inventory=data,screened_top=top,grouped_rate=group_rates,tables=tables,
       column_order=['other physical words','other oriented FP words','complete ordinary C short bubble'],
       scope='counts of the specified direct or tomography evaluator, after removing the exact screened zero and combining the verified ordinary self-energy family at every lower arity. No full amplitude run.'),indent=2))
if __name__=='__main__':main()
