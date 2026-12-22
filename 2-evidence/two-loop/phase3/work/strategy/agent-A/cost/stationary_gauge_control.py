"""Check the full flat metric gauge condition on the actual rational bosonic and two-gravitino perturbiner roots."""
from collections import Counter
from fractions import Fraction as Q
from time import process_time
import json
from marked_physical_control import actual
from price_root_profiles import COST,check_stop
from bench_b21_join import single_core

def main():
    single_core();check_stop();st=process_time();site,data=actual();ps=site['momenta'];dual=(5,6,7,8,9,0,1,2,3,4,10)
    stats=Counter();nonzero=[];wrong=Counter();forms=Counter()
    for (m,f),h in data.items():
        k=tuple(sum(ps[i][j] for i in range(9) if (m>>i)&1) for j in range(11));p=tuple(k[i] for i in dual)
        group='two-spin' if m&384==384 else 'bosonic'
        if f==0:
            def val(i,j):return h.get(11*min(i,j)+max(i,j),0)
            trace=sum(val(i,dual[i]) for i in range(11));div=[sum(k[i]*val(i,j) for i in range(11)) for j in range(11)]
            residue=[2*x-trace*y for x,y in zip(div,p)]
            stats[group,'total']+=1;stats[group,'composite']+=int(m.bit_count()>1);stats[group,'traceful']+=int(bool(trace))
            stats[group,'trace_compensation']+=int(any(div) and not any(residue))
            if any(residue):
                wrong[group,'full']+=1
                bad=[j for j in (4,9) if residue[j]]
                if bad:wrong[group,'normal']+=1
                nonzero.append([m,group,[str(t) for t in residue]])
        if f==1:
            d={}
            for mask,v in h.items():
                for j in range(11):
                    if (mask>>j)&1 and k[j]:
                        s=mask^(1<<j);d[s]=d.get(s,0)+(-1)**((s% (1<<j)).bit_count())*v*k[j]
            forms[group,'total']+=1;forms[group,'violations']+=int(any(d.values()))
    report=lambda d:{' '.join(k):v for k,v in d.items()}
    out=dict(metric=report(stats),nonzero_metric_conditions=report(wrong),first_nonzero_examples=nonzero[:4],forms=report(forms),cpu_s=process_time()-st)
    check_stop();(COST/'stationary-gauge-control.json').write_text(json.dumps(out,indent=2)+'\n','ascii');print(out['metric'],out['nonzero_metric_conditions'],out['forms'],flush=True)
if __name__=='__main__':main()
