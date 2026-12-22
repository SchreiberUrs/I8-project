"""Joint rank and polarization portfolio, evaluating the entire transverse-torus weight inventory."""
from collections import Counter
from functools import cache
from pathlib import Path
import argparse
import json
import numpy as np
from B18_flags import WORK,publish
from B19_price import a,b,upper
from B19_mergers import apply as merge_rates

@cache
def archive(kind,d):
    name=f'B19-torus-trees-{kind}-{d}';doc=b(name)
    with np.load(WORK/(name+'.npz')) as z:return z['counts'],z['outer'],z['labels'],doc['keys']
@cache
def flow():
    res={}
    for tag in ('tight','4-1-4','7-0-2','6-1-2'):
        t=a('A0021-lower-flow-'+tag);res[t['hist']]={tuple(q['weights']):q for q in t['rows']}
    return res

def calculate(charts,files=None,final=False):
    S=b('B19-sites');r5=a('A0021-rankfive');base=a('A0021-price-pooled');A21=a('A0021-final-price')
    U=base['units'];keys=list(U);ki={k:i for i,k in enumerate(keys)}
    generic=np.array([z['seconds'] for z in U.values()])
    if final:
        from B19_upper_axes import upper as fixed_upper
        u,c=fixed_upper(keys)
    else:u,c=upper(keys,principal=True)
    gs=a('A0012-grouped-price')['grouped_rate']
    P=[a('A0021-rank4-price')['paired_rank_four_phases'],A21['rank_five_phases'],base['phases'],base['phases']]
    dlist=(3,2,2,1);alltabs=[];idxmeta=[];allrates=[]
    ranks=(4,5,6,7);bud=[r5['total'],r5['upper_on_rank_above_four'],S['total_projected_tails']['5'],S['total_projected_tails']['6'],0]
    budgets=[x-y for x,y in zip(bud,bud[1:])]
    setup=[];sites={}
    for r,dim in enumerate(ranks):
        s=0.;hc=[]
        for n,d in S['sites'].items():
            v=d['zero_grade_sites'] if dim==4 else d['nonzero_jet_schedule'].get(str(dim-4),{}).get('off_centre_tuples',0)
            hc.append(v)
            mx=max(P[r][str(t)]['common'] for t in range(4,max(4,int(n)+int(n)%2)+1,2))
            s+=v*sum(base['all_species_blind_geometries'][n])*mx
        setup.append(s);sites[dim]=hc
        def unit(k,o):
            n=sum(map(int,k.split(',')));v=str(max(4,n+n%2));ph=P[r][v]
            return o[0]*ph['physical']+o[1]*ph['FP']+o[2]*gs[v]
        rates=np.array([min(u['seconds'],unit(k,u['orbits'])) for k,u in U.items()])
        alltabs.append({});idxmeta.append({});allrates.append(rates)
        for kind in charts:
            f,outer,lab,keys0=archive(kind,dlist[r]);assert keys0==keys
            # Column-major by comparison site, for efficient trial mask flips.
            T=np.asarray(f.T,dtype='float64',order='C')*rates[:,None]
            if kind=='metric':
                tight=flow()
                for k,v in tight.items():
                    j=ki[k]
                    for i in np.flatnonzero(outer==j):
                        n=sum(map(int,k.split(',')));w=tuple(map(int,lab[i,:n,0]))
                        q=v[w];assert f[i,j]==1
                        T[j,i]=min(T[j,i],unit(k,q['orbits']),q['seconds_per_read'])
            merge_rates(T,rates,unit,keys,kind,dlist[r],outer,lab,extra=final)
            if files:
                # Optional certified charge-specific ceilings organized by chart, rank, and actual external weights.
                for q in files.get((kind,dlist[r]),()):
                    j=ki[q['outer']]
                    ix=np.flatnonzero(outer==j);active=ix[q['select'](lab[ix],r)]
                    if len(active):T[j,active]=np.minimum(T[j,active],unit(q['outer'],q['orbits']))
            alltabs[-1][kind]=T;idxmeta[-1][kind]=(outer,lab,f)
    old=a('A0012-price');pol={k:v['priced_rank'] for k,v in a('A0013-pole-price')['histogram'].items()}
    ordinary={','.join(map(str,(h,c,s))):pol[','.join(map(str,(h,c,s)))]+(x if h+c+s<5 and c else w)
             for h,c,s,x,w in a('A0013-pole-dimensions_ambient')['rows']}
    sumall=[{c:t.sum(axis=0) for c,t in rr.items()} for rr in alltabs]
    def opt(tomo,coef):
        allowed=[ki[k] for k in tomo];fixedcost=np.array([tomo[k]*v+coef*tomo[k]**3 if k in tomo else 0 for k,v in zip(keys,generic)])
        uall=u.sum(axis=0)
        def compute(mask,scores,detail=False,flip=None):
            sgn=0. if flip is None else (1. if mask[flip] else -1.)
            if flip is not None:extra=sgn*(uall[flip]-fixedcost[flip])
            else:extra=0.
            hi=float(uall[~mask].sum());fit=float(fixedcost[mask].sum())
            best=[];sel=[]
            for rr,(t,scs) in enumerate(zip(alltabs,scores)):
                poss=[]
                for chart,vals in scs.items():
                    pred=vals if flip is None else vals+sgn*t[chart][flip]
                    i=int(pred.argmax());poss.append((float(pred[i]),chart,i))
                v,chart,i=min(poss);best.append(v);sel.append((chart,i))
            counts=[0]*4
            for j,cap in enumerate(budgets):counts[int(np.argmax(best[:j+1]))]+=cap
            lower=sum(z*v for z,v in zip(counts,best));total=lower+sum(setup)+hi+fit+extra
            if not detail:return total
            det=[]
            for r,((kind,i),x,n) in enumerate(zip(sel,best,counts)):
                out,lab,p=idxmeta[r][kind];j0=out[i];k=keys[j0];length=sum(map(int,k.split(',')))
                col=alltabs[r][kind][:,i].copy();col[mask]=0;j=int(col.argmax())
                det.append(dict(chart=kind,rank=ranks[r],outer=k,weights=lab[i,:length,:dlist[r]].tolist(),
                       whole_per_row=x,rows=n,largest_inserted=keys[j],occurrences=int(p[i,j]),
                       insertion_per_row=float(col[j]),cell=float(col[j]*n),bare_per_row=float(col[j0])))
            return dict(seconds=total,lower=lower,upper=hi,tomography=fit,rank_details=det,shared_period_setup=setup,
                        fitted={k:tomo[k] for k,on in zip(keys,mask) if on},
                        interpolation=float(sum(coef*tomo[k]**3 for k,on in zip(keys,mask) if on)))
        empty=np.zeros(len(keys),dtype=bool);bestmask=empty.copy();bestval=compute(empty,sumall)
        # Use the old fitted schedule and an empty schedule as two inexpensive initial policies.
        seeded=np.array([k in A21['models']['angular,supplied_duals']['interpolated'] and k in tomo for k in keys])
        for begin in (empty,seeded):
            mask=begin.copy();scs=[{k:(s.copy() if not any(mask) else t[k][~mask].sum(axis=0)) for k,s in aa.items()} for t,aa in zip(alltabs,sumall)]
            v=compute(mask,scs)
            while True:
                winner=None;v0=v
                for j in allowed:
                    z=compute(mask,scs,flip=j)
                    if z<v0*(1-1e-13):winner=j;v0=z
                if winner is None:break
                sgn=1. if mask[winner] else -1.
                for t,aa in zip(alltabs,scs):
                    for k,s in aa.items():s+=sgn*t[k][winner]
                mask[winner]=not mask[winner];v=v0
            if v<bestval:bestmask=mask.copy();bestval=v
        scs=[{k:t[~bestmask].sum(axis=0) for k,t in row.items()} for row in alltabs]
        return compute(bestmask,scs,True),compute(empty,sumall,True)
    models={}
    for n,x in [('angular',pol),('ordinary',ordinary)]:
        for nm,rate in [('supplied',0),('one_prime',old['fixed_prime_seconds_per_cubic_unit']),('rational_proxy',old['exact_rational_seconds_per_cubic_unit'])]:
            models[n+','+nm],direct=opt(x,rate)
    return dict(charts=charts,rank_budgets=budgets,sites=sites,upper_raw_evaluations=int(c.sum()),models=models,direct=direct)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('charts');ap.add_argument('--final',action='store_true');ap.add_argument('--verify',action='store_true');v=ap.parse_args()
    charts=v.charts.split(',');z=calculate(charts,final=v.final)
    if v.final:assert charts==['metric','mixed','form']
    stem='B19-final-price' if v.final else 'B19-principal-torus-price-'+v.charts.replace(',','-')
    publish(stem+'.json',z,v.verify)
    r=z['models']['angular,supplied'];print(r['seconds'],r['lower'],[(x['chart'],x['outer'],x['whole_per_row']) for x in r['rank_details']])
