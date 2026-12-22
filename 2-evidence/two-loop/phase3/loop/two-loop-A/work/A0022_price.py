"""Nested three- through seven-plane graph schedules, complete normal screens and all allowed one-mergers."""
from collections import Counter,defaultdict
from itertools import combinations
from pathlib import Path
from time import perf_counter
import json,sys
import numpy as np
from A0022_all_normal import B,canonical,merges
from A0021_portfolio import phases
from A0019_primitive_price import load
from A0013_angular_transfer import controls
from B19_torus_price import archive
from B19_mergers import separate,permitted
from B19_torus_trees import hard
from B19_upper_axes import upper
def readB(k):return json.loads((B/(k+'.json')).read_bytes())
def price_phase(historical_initial=False):
    base=load('A0021-price-pooled');old=load('A0021-complete-price')
    three={s:dict(p) for s,p in base['phases'].items()}
    for x in load('A0022-rank-three-period')['rows']:
        n=str(x['valence']);f=base['phases'][n]['machine_factor'];m=x['merge_seconds'];a,b=x['numerator_seconds']
        three[n]=dict(physical=f*(a+m),FP=f*(b+m),common=f*(x['Gaussian_seconds']+x['projective_seconds']),machine_factor=f)
    four=load('A0021-rank4-price')['paired_rank_four_phases']
    # Embedding a rank-three tuple in a four-coordinate route is an available implementation for each phase.
    if historical_initial:return [three,four,old['rank_five_phases'],base['phases'],base['phases']]
    for n,v in three.items():
        for name in ('physical','FP','common'):v[name]=min(v[name],four[n][name])
    return [three,four,old['rank_five_phases'],base['phases'],base['phases']]
def axes_key(word,data):
    # Label permutations within a species preserve all three word counts.
    return tuple(tuple(sorted(tuple(map(int,v)) for w,v in zip(word,data) if w==s)) for s in 'HCS')
def run():
    st=perf_counter();controls();src=load('A0021-price-pooled');keys=list(src['units']);pos={k:i for i,k in enumerate(keys)}
    nvals={k:sum(map(int,k.split(','))) for k in keys};P=price_phase('initial' in sys.argv);g=load('A0012-grouped-price')['grouped_rate']
    oldB=readB('B19-final-price');oldA=load('A0021-complete-price');dlist=[3,3,2,2,1];oldBud=oldA['nested_budgets'];total=oldA['total']
    cut=load('A0022-rank-three-syzygies')['upper_above_three'];root=Path(__file__).resolve().parent
    if (root/'A0022-orthogonal-components.json').exists():total=min(total,load('A0022-orthogonal-components')['budgets']['swap_bound']['total'])
    budgets=[total-cut,cut-sum(oldBud[1:]),*oldBud[1:]]
    if 'initial' not in sys.argv and (root/'A0022-support.json').exists():
        support=load('A0022-support');total=support['total'];cut=support['above_three'];budgets=support['rank_bins']
    assert min(budgets)>=0 and sum(budgets)==total
    norm=[{(k,tuple(w)):v for k,w,v in load('A0022-all-normal-'+tag)['rows']} for tag in ('outer','merge')]
    joint={};projected={};inputs=[]
    for fn in ([] if 'initial' in sys.argv else [root/'A0022-joint-first.json']):
        data=json.loads(fn.read_bytes())
        for k,rows,counts in data['entries']:
            word=''.join(s*j for s,j in zip('HCS',map(int,k.split(','))));joint[k,axes_key(word,rows)]=counts
        inputs.append(fn.name)
    if (root/'A0022-hist-bound.json').exists():
        projected={k:v for k,v in load('A0022-hist-bound')['maxima']}
    U,H=upper(keys);raw=H.sum(axis=0);old=load('A0012-price');BG=readB('B19-sites')
    plans=[('direct',{},0),('angular',oldB['models']['angular,supplied']['fitted'],0),
        ('one_prime',oldB['models']['angular,one_prime']['fitted'],old['fixed_prime_seconds_per_cubic_unit']),
        ('rational',oldB['models']['angular,rational_proxy']['fitted'],old['exact_rational_seconds_per_cubic_unit'])]
    # Every fixed mask below is a legitimate complete schedule. Further masks only improve the minimum.
    if 'short' in sys.argv:plans=plans[:2]
    proposal={};other=Counter();setup=[];sitecounts=[];worst={name:[] for name,_,__ in plans};candidates=[];valid_mergers=0
    for r,d in enumerate(dlist):
        controls();rank=r+3;ph=P[r]
        def unit(k,o):
            n=nvals[k];v=str(max(4,n+n%2));m=ph[v]
            return o[0]*m['physical']+o[1]*m['FP']+o[2]*g[v]
        rates=np.array([min(v['seconds'],unit(k,v['orbits']),unit(k,projected[k]) if k in projected else np.inf) for k,v in src['units'].items()])
        t=0;sites={}
        for ar,rec in BG['sites'].items():
            n=int(ar);nb=rec['zero_grade_sites'] if rank<=4 else rec['nonzero_jet_schedule'].get(str(rank-4),{}).get('off_centre_tuples',0)
            sites[n]=nb;t+=nb*sum(src['all_species_blind_geometries'][ar])*max(ph[str(k)]['common'] for k in range(4,max(4,n+n%2)+1,2))
        setup.append(t);sitecounts.append(sites)
        pick={name:g for name,tab,g in plans}
        best={k:(float('inf'),None) for k in pick}
        for chart in ('mixed','form','metric'):
            controls();f,outer,lab,k0=archive(chart,d);assert keys==k0
            T=np.asarray(f.T,dtype=float,order='C')*rates[:,None]
            for j,k in enumerate(keys):
                ix=np.flatnonzero(outer==j)
                if not len(ix):continue
                w=separate(k,chart);n=len(w);hw=np.array(hard(chart,3)[1]);subgroup=defaultdict(list)
                for i in ix:subgroup[tuple(map(int,lab[i,:n,0]))].append(i)
                for ww,idx in subgroup.items():
                    ids=np.array(idx,dtype=np.intp);oc=norm[0][canonical(w,ww)];T[j,ids]=np.minimum(T[j,ids],unit(k,oc))
                    if n<7:continue
                    for a,b,sp,ks,ws in merges(w,ww):
                        if b<4 and not permitted(sp,hw[a]+hw[b]):continue
                        col=pos[ks];save=max(0.,rates[col]-unit(ks,norm[1][ks,ws]))
                        if not save:continue
                        ok=permitted(sp,lab[ids,a,:d]+lab[ids,b,:d]);m=ids[ok];T[col,m]-=save
                        valid_mergers+=len(m)
                # Only candidate target species can appear in the joint lookup.
                if any(s==k for s,_ in joint):
                    for i in ix:
                        o=joint.get((k,axes_key(w,lab[i,:n,:d])))
                        if o is not None:T[j,i]=min(T[j,i],unit(k,o))
            assert T.min()>-1.e-3
            for label,fit,coef in plans:
                mk=np.array([k in fit for k in keys]);score=T[~mk].sum(axis=0);i=int(score.argmax());v=float(score[i])
                col=T[:,i].copy();col[mk]=0;active=np.argsort(col)[::-1][:5]
                diag=dict(rank=rank,chart=chart,outer=keys[outer[i]],index=i,weights=lab[i,:nvals[keys[outer[i]]],:d].tolist(),
                    per_row=v,largest_five=[[keys[e],int(f[i,e]),float(col[e])] for e in active],bare=float(col[outer[i]]))
                if v<best[label][0]:best[label]=(v,diag)
                if label=='angular':
                    # Deterministic frontier for independently replayable successive joint refinements.
                    take=np.argsort(score,kind='stable')[-100:][::-1]
                    candidates.append([rank,chart,[[int(j),keys[outer[j]],float(score[j]),lab[j,:nvals[keys[outer[j]]],:d].tolist()] for j in take]])
            del T
        for k in best:worst[k].append(best[k][1])
    models={}
    for label,tab,coef in plans:
        det=worst[label];vs=[q['per_row'] for q in det];used=[0]*len(vs)
        for i,v in enumerate(budgets):used[int(np.argmax(vs[:i+1]))]+=v
        low=sum(x*y for x,y in zip(vs,used));hi=sum(x for x,k in zip(U.sum(axis=0),keys) if k not in tab)
        tomo=sum(v*src['units'][k]['seconds']+coef*v**3 for k,v in tab.items())
        for z,nn in zip(det,used):z['allocated']=nn;z['largest_cell']=nn*z['largest_five'][0][2]
        models[label]=dict(seconds=low+hi+tomo+sum(setup),lower=low,upper=hi,tomography=tomo,paid_rows=used,ranks=det,fit=tab)
    return dict(weighted_rank_bins=budgets,support=total,cumulative_above_three=cut,rank_phase_data=P[0],all_common_sites=sitecounts,
        period_setup=setup,upper_raw=int(raw.sum()),multiaxis_receipts=inputs,valid_one_merger_occurrences=valid_mergers,models=models,
        run_candidate_sets=candidates,seconds=perf_counter()-st)
if __name__=='__main__':print(json.dumps(run(),indent=2))
