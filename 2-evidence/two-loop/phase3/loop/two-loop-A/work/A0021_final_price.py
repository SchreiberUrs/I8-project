"""Final three-rank portfolio, with the rational mass-pole evaluation of every single merger."""
from time import perf_counter
import json,sys
import physical_gravitino_cut
import numpy as np
from A0019_primitive_price import load,key
from A0013_angular_transfer import controls
from A0021_portfolio import phases,geometry,hist

def calculate(mode):
    controls();st=perf_counter();allowed_modes=('final','no_medium','no_poles','unshared','initial','seven','seven_unshared','small_sites','principal','principal_unshared','mixed','mixed_flow','metric_mergers','mixed_mergers','metric_tangent','mixed_tangent','mixed_complete')
    assert mode in allowed_modes
    r4=load('A0021-rank4-price');r5=load('A0021-rankfive');p=load('A0021-ranktwo-flow');g=load('A0012-grouped-price')['grouped_rate']
    b=load('A0021-price-pooled');ph=phases();small=[r4['paired_rank_four_phases'],{}]
    for n,y in ph.items():small[1][str(n)]=dict(y)
    for x in load('A0021-rank5-period')['rows']:
        a,c=x['numerator_seconds'];m=x['merge_seconds'];n=x['valence'];f=ph[n]['machine_factor']
        small[1][str(n)]=dict(physical=f*(a+m),FP=f*(c+m),common=f*(x['Gaussian_seconds']+x['projective_seconds']),machine_factor=f)
    mixed=mode.startswith('mixed')
    supplement=mode=='mixed_complete'
    tangent=mode.endswith('_tangent') or supplement
    merged=tangent or mode.endswith('_mergers')
    principal=mode.startswith('principal') or mixed or merged
    compact=principal or mode=='small_sites'
    seven=compact or mode in ('seven','seven_unshared')
    if seven:
        angular_rank=load('A0021-rankseven')
        sites_four=load('A0021-compact-sites') if compact else angular_rank
        small.extend([{str(n):y for n,y in ph.items()} for _ in (6,7)])
    portfolio_ranks=range(len(small))
    cert=load('A0021-pole-upper');assert len(cert['singleton_poles'])==8 and cert['distinct_poles']==3
    mass=load('A0021-principal-upper' if principal else 'A0021-pole-many')['partition_price']
    keys=list(b['units']);K={k:i for i,k in enumerate(keys)};rates=np.array([b['units'][k]['seconds'] for k in keys]);nrows=len(keys)
    high_raw=np.zeros((2,nrows),dtype=np.int64);high_cost=np.zeros((2,nrows));pre_raw=0;after_raw=0
    for row,z in p['raw_upper_detail'].items():
        h,a,c,_,_=row.split(',');h,a,c=map(int,(h,a,c));k=K[z['local_hist']];nn=z['subtree_partitions']
        if a+c:
            rec=mass[f'{a},{c}'];assert rec['partitions']==nn
            num=rec['old'] if mode=='no_poles' else rec['new']
            raw=8*231*num;val=z['total']*num/rec['old']
        else:raw=231*8;val=z['total']
        high_raw[h,k]+=raw;high_cost[h,k]+=val
        if a+c==1:pre_raw+=12*16*231*nn;after_raw+=raw
    assert np.allclose(sum(sum(q.values()) for q in p['raw_upper_costs']),sum(z['total'] for z in p['raw_upper_detail'].values()))
    obs=load('A0021-mixed-trees' if mixed else 'A0020-weighted-trees')['rows']
    P=np.array([[v.get(k,0) for k in keys] for h,w,v in obs],dtype=np.int64)
    def unit(k,counts,r,geom=0):
        n=sum(map(int,k.split(',')));v=str(max(4,n+n%2));x=small[r][v]
        p0,f,b0=counts
        return p0*x['physical']+f*x['FP']+b0*g[v]+geom*x['common']
    include=mode in ('unshared','seven_unshared','principal_unshared')
    base=[np.array([unit(k,v['orbits'],r,v['geometry_packets'] if include else 0) for k,v in b['units'].items()]) for r in portfolio_ranks]
    tables=[P*v for v in base]+([] if seven else [P*rates]);tight={}
    files=['lower-flow-tight','lower-flow-4-1-4','lower-flow-7-0-2','lower-flow-6-1-2']
    if mode=='initial':files=files[:1]
    if mixed:
        files=[]
        if mode in ('mixed_flow','mixed_mergers','mixed_tangent','mixed_complete'):
            screened=load('A0021-mixed-screen')['rows']
            if supplement:screened=screened+load('A0021-outer-supplement')['rows']
            for row in screened:
                tight.setdefault(row['hist'],{})[tuple(row['weights'])]=row
    for f in files:
        z=load('A0021-'+f);tight[z['hist']]={tuple(z['weights']):z for z in z['rows']}
    for i,(k,weights,counts) in enumerate(obs):
        if k not in tight:continue
        if tuple(weights) not in tight[k]:continue
        row=tight[k][tuple(weights)];j=K[k];assert P[i,j]==1
        for r in portfolio_ranks:tables[r][i,j]=unit(k,row['orbits'],r,row['period_packets'] if include else 0)
        if not seven:tables[2][i,j]=row['seconds_per_read']
    if merged:
        from A0021_merge_screen import channels
        audited={(v['hist'],tuple(v['weights'])):v for v in load('A0021-merger-screen')['rows']}
        for i,(outer,w,outer_counts) in enumerate(obs):
            if len(w)!=9:continue
            for (k,x),m in channels(outer,tuple(w)).items():
                row=audited.get((k,x))
                if row is None:continue
                j=K[k]
                for r in portfolio_ranks:
                    tables[r][i,j]-=m*max(0.,base[r][j]-unit(k,row['orbits'],r))
            assert all(min(v[i])>=-1.e-4 for v in tables)
    rowsets=[obs for _ in tables];secondaries=[]
    if tangent:
        which='mixed' if mixed else 'four'
        options=dict(load('A0021-tangent-trees')['rank_four_frontiers'][which]);ex=[];rows=[]
        if supplement:options.update(load('A0021-tangent-bosons')['rank_four_frontiers'][which])
        for i,(k,w,y) in enumerate(obs):
            for extra,d in options.get(i,[(None,y)]):
                # The exact one-Cartan screened cost and the two-Cartan species bound
                # are both valid separately on this refinement of the same product.
                bound=np.array([d.get(j,0) for j in keys])*base[0]
                ex.append(np.minimum(tables[0][i],bound));rows.append((k,w,d));secondaries.append(extra)
        rowsets[0]=rows;tables[0]=np.array(ex)
    total=r5['total'];hi4=r5['upper_on_rank_above_four'];hi5=r5['upper_on_rank_above_five']
    if mode=='no_medium':hi5=hi4
    budgets=[total-hi4,hi4-hi5,hi5]
    if seven:budgets=angular_rank['rank_4_to_7_budgets']
    fixed=[0. for _ in small];siteinfo={}
    for nstr,v in r5['by_arity'].items():
        n=int(nstr)
        if n<5:continue
        ns=(v['largest_section_space_by_jet']['0'],v['five_plane_sites'] if mode!='no_medium' else 0)
        if seven:ns=sites_four['sites_rank_4_to_7_by_arity'][str(n)]
        geom=hist(n);charges=[]
        for r,num in enumerate(ns):
            maximum=max(small[r][str(k)]['common'] for k in range(4,max(4,n+n%2)+1,2))
            c=num*geom*maximum if not include else 0
            fixed[r]+=c;charges.append(c)
        siteinfo[n]=dict(sites=ns,geometries_per_site=geom,periods=charges)
    pole=load('A0013-pole-price')['histogram'];old=load('A0012-price')
    od={key((h,c,s)):pole[key((h,c,s))]['priced_rank']+(f if h+c+s<5 and c else w) for h,c,s,f,w in load('A0013-pole-dimensions_ambient')['rows']}
    Nbase={'angular':{k:v['priced_rank'] for k,v in pole.items()},'ordinary':od}
    def model(N,coef):
        allow=[i for i,k in enumerate(keys) if k in N];charge=np.array([N[k]*a+coef*N[k]**3 if k in N else 0 for k,a in zip(keys,rates)])
        def cost(mask,full=False):
            sheets=[v[:,~mask].sum(axis=1) for v in tables];ix=[int(v.argmax()) for v in sheets];prices=[v[i] for v,i in zip(sheets,ix)]
            allocated=[0]*len(budgets)
            for r,cap in enumerate(budgets):
                chosen=r-int(np.argmax(prices[:r+1][::-1])) if compact else int(np.argmax(prices[:r+1]))
                if r==2 and mode=='no_medium':chosen=2 if prices[2]>=prices[0] else 0
                allocated[chosen]+=cap
            lo=[float(a*x) for a,x in zip(allocated,prices)];up=float(high_cost[:,~mask].sum());tomo=float(charge[mask].sum())
            amount=sum(lo)+sum(fixed)+up+tomo
            if not full:return amount
            lower={}
            ranknames=('four','five','six','seven') if seven else ('four','five','generic')
            for r,i,pr,t in zip(ranknames,ix,prices,range(len(ranknames))):
                a=tables[t][i].copy();a[mask]=0;j=int(a.argmax())
                lower[r]=dict(rows=allocated[t],outer=rowsets[t][i][0],weights=rowsets[t][i][1],whole_per_row=float(pr),numerator_or_direct=lo[t],
                    largest_inserted=keys[j],occurrences=int(rowsets[t][i][2].get(keys[j],0)),insertion_per_row=float(a[j]),cell=float(a[j])*allocated[t])
                if tangent and t==0:lower[r]['second_cartan_weights']=secondaries[i]
            high=high_cost.copy();high[:,mask]=0;u,v=np.unravel_index(high.argmax(),high.shape)
            return dict(seconds=amount,lower=lower,upper_direct=up,tomography=tomo,shared_periods=fixed,
                largest_upper_cell=[('0,10,0','1,9,0')[u],keys[v],int(high_raw[u,v]),float(high[u,v])],
                interpolated={k:N[k] for k,on in zip(keys,mask) if on},interpolation=sum(coef*N[k]**3 for k,on in zip(keys,mask) if on))
        empty=np.zeros(nrows,dtype=bool);heur=empty.copy()
        for i in allow:
            heur[i]=charge[i]<high_cost[:,i].sum()+sum(n*v[:,i].max() for n,v in zip(budgets,tables))
        best=empty.copy();v=cost(best)
        for start in (empty,heur):
            mask=start.copy();s=cost(mask)
            while True:
                chosen=None;w=s
                for i in allow:
                    mask[i]=not mask[i];q=cost(mask);mask[i]=not mask[i]
                    if q<w*(1-1e-13):w=q;chosen=i
                if chosen is None:break
                s=w;mask[chosen]=not mask[chosen]
            if s<v:best=mask;v=s
        return cost(best,True),cost(empty,True)
    models={}
    for label,N in Nbase.items():
        for name,coef in [('supplied_duals',0),('one_prime',old['fixed_prime_seconds_per_cubic_unit']),('rational_proxy',old['exact_rational_seconds_per_cubic_unit'])]:
            models[label+','+name],direct=model(N,coef)
    return dict(stage=mode,total=total,nested_budgets=budgets,rank_five_phases=small[1],momentum_sites=siteinfo,
        raw_upper_evaluations=int(high_raw.sum()),original_one_merger_evaluations=pre_raw,actual_one_merger_evaluations=after_raw,
        total_raw_upper_graph_forecast=float(high_cost.sum()),models=models,strict_direct=direct,seconds=perf_counter()-st)
if __name__=='__main__':print(json.dumps(calculate(sys.argv[1] if len(sys.argv)>1 else 'final'),indent=2))

