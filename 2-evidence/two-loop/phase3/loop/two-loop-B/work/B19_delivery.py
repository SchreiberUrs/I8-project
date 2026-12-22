"""Fully direct and interpolation-price companions of the multi-current A22-support schedule."""
import argparse

import numpy as np
from B18_flags import publish
from B19_a22_inputs import frozen
from B19_price import a,b
from B19_torus_price import archive
from B19_upper_axes import upper


def compute():
    final=b('B19-dressed-price');prior=b('B19-charged-price');ref=frozen('A0022-price-joint1')
    base=a('A0021-price-pooled');U=base['units'];keys=list(U);pos={k:i for i,k in enumerate(keys)}
    old=a('A0012-price');g=a('A0012-grouped-price')['grouped_rate']
    pr4=a('A0021-rank4-price')['paired_rank_four_phases'];pr5=a('A0021-complete-price')['rank_five_phases']
    phases=(ref['rank_phase_data'],pr4,pr5,base['phases'],base['phases'])
    F=ref['models']['angular']['fit'];hi,unused=upper(keys);hi=hi.sum(axis=0)
    bags=[]
    for r,(row,p) in enumerate(zip(final['rank_details'],phases)):
        d=(3,3,2,2,1)[r];f,ix,lab,labels=archive(row['chart'],d);assert labels==keys
        charges={}
        for k in F:
            n=sum(map(int,k.split(',')));v=str(max(4,n+n%2))
            y,z,w=U[k]['orbits'];unit=min(U[k]['seconds'],y*p[v]['physical']+z*p[v]['FP']+w*g[v])
            charges[k]=f[:,pos[k]].astype(float)*unit
        bags.append(charges)
    def value(mask,coef):
        mask=set(mask);added=[k for k in F if k not in mask]
        rows=[]
        for row,bag in zip(final['rank_details'],bags):
            # The supremum of the reinstated columns over ALL classically allowed rows
            # also covers products outside the 100-row angular frontier.
            extra=float(np.max(sum((bag[k] for k in added),0.0))) if added else 0.
            rows.append(row['whole_per_row']+extra)
        n=[0]*5
        for i,count in enumerate(final['rank_budgets']):n[max(range(i+1),key=rows.__getitem__)]+=count
        low=sum(x*y for x,y in zip(rows,n))
        high=sum(v for k,v in zip(keys,hi) if k not in mask)
        tomo=sum(F[k]*U[k]['seconds']+coef*F[k]**3 for k in mask)
        return dict(seconds=low+high+tomo+final['shared_periods'],lower=low,upper=float(high),tomography=tomo,
                    whole_row_ceilings=rows,paid_rows=n,fitted={k:F[k] for k in F if k in mask})
    direct=value((),0)
    models={}
    for label,coef in [('supplied',0),('one_prime',old['fixed_prime_seconds_per_cubic_unit']),('rational_proxy',old['exact_rational_seconds_per_cubic_unit'])]:
        # Compare the direct schedule, the existing matched-support masks, and a handful
        # of nested masks ordered by the individual fitted dimension.
        candidates=[[],list(F),[k for k in prior['models']['angular,'+label]['fitted'] if k in F]]
        ordering=sorted(F,key=F.get)
        candidates.extend(ordering[:i] for i in range(1,len(ordering)))
        models[label]=min((value(v,coef) for v in candidates),key=lambda q:q['seconds'])
        assert models[label]['seconds']<=direct['seconds']
    assert abs(value(F,0)['seconds']-final['graph_worker_seconds'])<10
    assert models['supplied']['seconds']<=final['graph_worker_seconds']+10
    return dict(models=models,fully_direct=direct,old_A22_direct=ref['models']['direct']['seconds'],
                rank_budgets=final['rank_budgets'],shared_periods=final['shared_periods'],
                rationale='Reinstate unfitted channels over every labelled stationary tree using the maximum of their summed direct costs on the full transverse inventory of the selected chart. Nonlinear tomography uses the pinned A12 tariffs.')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');v=p.parse_args()
    v0=compute();publish('B19-delivery-price.json',v0,v.verify)
    print(v0['fully_direct']['seconds'],[(k,t['seconds']) for k,t in v0['models'].items()])
