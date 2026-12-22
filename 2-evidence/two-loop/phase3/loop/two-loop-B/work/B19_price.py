"""Benchmark-transfer portfolio with actual finite locations for all three lower period ranks."""
from pathlib import Path
import argparse
import json
import numpy as np
from B18_flags import WORK,publish

A=WORK.parents[1]/'two-loop-A/work'
def load(p):return json.loads(p.read_bytes())
def a(name):return load(A/(name+'.json'))
def b(name):return load(WORK/(name+'.json'))

def upper(keys,principal=False):
    pos={k:i for i,k in enumerate(keys)}
    values=np.zeros((2,len(keys)));counts=np.zeros(values.shape,dtype='int64')
    c=a('A0021-principal-upper' if principal else 'A0021-pole-many')['partition_price']
    for label,v in a('A0021-ranktwo-flow')['raw_upper_detail'].items():
        h,i,j,*_=label.split(',');index=(int(h),pos[v['local_hist']])
        if int(i)+int(j):
            row=c[i+','+j];assert row['partitions']==v['subtree_partitions']
            count=row['new'];cost=v['total']*count/row['old']
        else:count=1;cost=v['total']
        counts[index]+=8*231*count;values[index]+=cost
    assert counts.sum()==(291115440 if principal else 507745392)
    return values,counts

def calculate(kind,screen=None):
    baseline=a('A0021-final-price');base=a('A0021-price-pooled');units=base['units'];keys=list(units);pos={k:i for i,k in enumerate(keys)}
    hist=base['all_species_blind_geometries']
    S=b('B19-sites');R=a('A0021-rankfive')
    budgets=[R['total']-R['upper_on_rank_above_four'],R['upper_on_rank_above_four']-S['total_projected_tails']['5'],S['total_projected_tails']['5']]
    g=a('A0012-grouped-price')['grouped_rate']
    ph=[a('A0021-rank4-price')['paired_rank_four_phases'],baseline['rank_five_phases'],base['phases']]
    def unit(k,oc,r):
        n=sum(map(int,k.split(',')));v=str(max(4,n+n%2));m=ph[r][v]
        return oc[0]*m['physical']+oc[1]*m['FP']+oc[2]*g[v]
    obs=(a('A0020-weighted-trees') if kind=='metric' else b('B19-form-trees'))['rows']
    P=np.array([[v.get(k,0) for k in keys] for _,w,v in obs],dtype='int64')
    rates=np.array([v['seconds'] for v in units.values()])
    fixed_upper,count_upper=upper(keys)
    tabs=[P*np.array([min(v['seconds'],unit(k,v['orbits'],r)) for k,v in units.items()]) for r in range(3)]
    if kind=='metric':
        tight={}
        for tag in ('tight','4-1-4','7-0-2','6-1-2'):
            z=a('A0021-lower-flow-'+tag);tight[z['hist']]={tuple(v['weights']):v for v in z['rows']}
    else:
        tight={} if screen is None else screen
    for i,(k,w,nums) in enumerate(obs):
        if k not in tight or tuple(w) not in tight[k]:continue
        t=tight[k][tuple(w)];j=pos[k];assert P[i,j]==1
        for r in range(3):tabs[r][i,j]=min(tabs[r][i,j],unit(k,t['orbits'],r),t.get('seconds_per_read',float('inf')))
    fixed=[];sites={}
    for ns,data in S['sites'].items():
        n=int(ns)
        vv=[data['zero_grade_sites']]+[data['nonzero_jet_schedule'].get(str(q),{}).get('off_centre_tuples',0) for q in range(1,4)]
        sites[ns]=vv
        fixed.append([v*sum(hist[ns])*max(ph[r][str(e)]['common'] for e in range(4,max(4,n+n%2)+1,2)) for r,v in enumerate([vv[0],vv[1],vv[2]+vv[3]])])
    setup=np.array(fixed).sum(axis=0).tolist()
    old=a('A0012-price');pole={k:v['priced_rank'] for k,v in a('A0013-pole-price')['histogram'].items()}
    def model(ch,coef):
        allow=[i for i,k in enumerate(keys) if k in ch]
        cost=np.array([ch[k]*v+coef*ch[k]**3 if k in ch else 0 for k,v in zip(keys,rates)])
        def value(mask,full=False):
            sets=[t[:,~mask].sum(axis=1) for t in tabs];idx=[int(q.argmax()) for q in sets];val=[q[i] for q,i in zip(sets,idx)]
            allocated=[0,0,0]
            for r,x in enumerate(budgets):allocated[int(np.argmax(val[:r+1]))]+=x
            lower=sum(z*v for z,v in zip(allocated,val));hi=float(fixed_upper[:,~mask].sum());tomo=float(cost[mask].sum())
            total=float(lower+hi+sum(setup)+tomo)
            if not full:return total
            detail=[]
            for r,(i,n,v) in enumerate(zip(idx,allocated,val)):
                q=tabs[r][i].copy();q[mask]=0;j=int(q.argmax())
                detail.append(dict(outer=obs[i][0],weights=obs[i][1],whole_per_row=float(v),rows=n,
                                   largest_inserted=keys[j],occurrences=int(P[i,j]),insertion_per_row=float(q[j]),cell=float(n*q[j])))
            u=fixed_upper.copy();u[:,mask]=0;h,j=np.unravel_index(u.argmax(),u.shape)
            return dict(seconds=total,lower=float(lower),upper=hi,tomography=tomo,rank_details=detail,
                        shared_period_setup=setup,largest_upper=[int(h),keys[j],int(count_upper[h,j]),float(u[h,j])],
                        interpolation=float(sum(coef*ch[k]**3 for k,on in zip(keys,mask) if on)),
                        fitted={k:ch[k] for k,yes in zip(keys,mask) if yes})
        empty=np.zeros(len(keys),dtype=bool);heur=empty.copy()
        for i in allow:heur[i]=cost[i]<fixed_upper[:,i].sum()+sum(cap*t[:,i].max() for cap,t in zip(budgets,tabs))
        best=empty.copy();vb=value(best)
        for start in (empty,heur):
            mask=start.copy();v=value(mask)
            while True:
                choice=None;v0=v
                for i in allow:
                    mask[i]=not mask[i];v1=value(mask);mask[i]=not mask[i]
                    if v1<v0*(1-1e-13):choice=i;v0=v1
                if choice is None:break
                mask[choice]=not mask[choice];v=v0
            if v<vb:best=mask;vb=v
        return value(best,True),value(empty,True)
    ambient={','.join(map(str,(h,c,s))):pole[','.join(map(str,(h,c,s)))]+(f if h+c+s<5 and c else w) for h,c,s,f,w in a('A0013-pole-dimensions_ambient')['rows']}
    out={}
    for name,ch in [('angular',pole),('ordinary',ambient)]:
        for label,coef in [('supplied',0),('one_prime',old['fixed_prime_seconds_per_cubic_unit']),('rational_proxy',old['exact_rational_seconds_per_cubic_unit'])]:
            out[name+','+label],direct=model(ch,coef)
    return dict(kind=kind,number_patterns=len(obs),sites=sites,nested_budgets=budgets,
                shared_period_setup=setup,upper_raw=int(count_upper.sum()),models=out,direct=direct)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('kind',choices=['form','metric']);p.add_argument('--verify',action='store_true');op=p.parse_args()
    r=calculate(op.kind);publish('B19-price-'+op.kind+'.json',r,op.verify)
    v=r['models']['angular,supplied'];print(op.kind,v['seconds'],v['lower'],v['upper'],[(z['outer'],z['whole_per_row']) for z in v['rank_details']])
