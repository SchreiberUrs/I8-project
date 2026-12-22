"""Mixed momentum-rank schedule with a conservative ceiling on period packets at each common site."""
from math import comb
from time import perf_counter
import json
import physical_gravitino_cut
import numpy as np
from A0019_primitive_price import load,key
from A0013_angular_transfer import controls
from A0021_portfolio import phases,hist,geometry

def calculate():
    controls();st=perf_counter();cert=load('A0021-lowrank');high=cert['upper_on_rows_with_rank_above_four'];total=cert['total'];low=total-high
    prev=load('A0021-ranktwo-flow');base=load('A0021-price-pooled');hd={k:v['seconds'] for k,v in base['units'].items()}
    keys=list(hd);obs=load('A0020-weighted-trees')['rows'];xref={k:i for i,k in enumerate(keys)}
    hi0=np.array([[d.get(k,0.) for k in keys] for d in prev['raw_upper_costs']])
    hi_raw=np.array([[d.get(k,0) for k in keys] for d in prev['per_outer_raw']],dtype=np.int64)
    phases0=phases();r4={str(n):dict(v) for n,v in phases0.items()}
    for row in load('A0021-rank4-period')['rows']:
        n=row['valence'];a,b=row['numerator_seconds'];mg=row['merge_seconds'];f=phases0[n]['machine_factor']
        if n==10:f=max(f,load('A0012-multiray-cs-4')['hodge_seconds']/a)
        r4[str(n)]=dict(physical=f*(a+mg),FP=f*(b+mg),common=f*(row['Gaussian_seconds']+row['projective_seconds']),machine_factor=f)
    g=load('A0012-grouped-price')['grouped_rate'];orig=load('A0012-price')
    def num(k,counts):
        n=sum(map(int,k.split(',')));b=str(max(4,n+n%2));p,f,z=counts
        return p*r4[b]['physical']+f*r4[b]['FP']+z*g[b]
    units={k:num(k,d['orbits']) for k,d in base['units'].items()}
    P=np.array([[z.get(k,0) for k in keys] for outer,w,z in obs],dtype=np.int64)
    lower=P*np.array([units[k] for k in keys]);higher=P*np.array(list(hd.values()));j=xref['5,0,4']
    special={tuple(x['weights']):x for x in load('A0021-lower-flow-5-0-4')['rows']}
    for i,(k,w,z) in enumerate(obs):
        if k=='5,0,4':
            data=special[tuple(w)];lower[i,j]=num(k,data['orbits']);higher[i,j]=data['seconds_per_read']
    rank4_sites={n:v['rank_four_momentum_sites_for_first_symbols'] for n,v in cert['by_arity'].items() if int(n)>=5}
    geom={}
    for n0,s in rank4_sites.items():
        n=int(n0);b=max(4,n+n%2)
        # All clustered momenta are sums of the same original labels. Charge the largest common
        # phase of any inserted arity up to n even if some geometries have no selected reading.
        v=max(r4[str(o)]['common'] for o in range(4,b+1,2))
        geom[n]=dict(sites=s,geometries_per_site=hist(n),worst_common_phase=v,seconds=s*hist(n)*v)
    fixed=sum(x['seconds'] for x in geom.values())
    pole=load('A0013-pole-price')['histogram']
    opole={key((h,c,s)):pole[key((h,c,s))]['priced_rank']+(f if h+c+s<5 and c else w)
        for h,c,s,f,w in load('A0013-pole-dimensions_ambient')['rows']}
    def model(N,unit):
        allowed=[i for i,k in enumerate(keys) if k in N]
        charge=np.array([N[k]*hd[k]+unit*N[k]**3 if k in N else 0 for k in keys])
        def test(mask,details=False):
            a=lower[:,~mask].sum(axis=1);b=higher[:,~mask].sum(axis=1)
            i=int(a.argmax());j=int(b.argmax());hv=high if b[j]>=a[i] else 0;lv=total-hv
            A=lv*a[i];B=hv*b[j];upper=float(hi0[:,~mask].sum());tomo=float(charge[mask].sum());v=A+B+upper+tomo+fixed
            if not details:return v
            def cell(tr,idx,n):
                arr=tr[idx].copy();arr[mask]=0;m=int(arr.argmax())
                return dict(outer=obs[idx][0],weights=obs[idx][1],outer_rows=n,inserted=keys[m],
                    occurrences_per_outer=int(P[idx,m]),bare_cost_per_outer=float(arr[m]),whole_per_outer=float(tr[idx,~mask].sum()),cell=n*float(arr[m]))
            z=hi0.copy();z[:,mask]=0;l,m=np.unravel_index(z.argmax(),z.shape)
            return dict(seconds=v,rank_four_only_numerator_and_grouped=A,high_rank_direct=B,rank_four_shared_periods=fixed,
                upper_direct=upper,tomography_with_interpolation=tomo,high_rank_cell=cell(higher,j,hv),rank_four_cell=cell(lower,i,lv),
                upper_cell=[['0,10,0','1,9,0'][l],keys[m],int(hi_raw[l,m]),float(z[l,m])],
                interpolated={k:N[k] for k,x in zip(keys,mask) if x},interpolation=sum(unit*N[k]**3 for k,x in zip(keys,mask) if x))
        empty=np.zeros(len(keys),dtype=bool);candidate=empty.copy()
        for i in allowed:
            if charge[i]<hi0[:,i].sum()+low*lower[:,i].max()+high*higher[:,i].max():candidate[i]=True
        best=empty.copy();v=test(best)
        for source in (empty,candidate):
            mask=source.copy();v0=test(mask)
            while True:
                winner=None;cost=v0
                for i in allowed:
                    mask[i]=not mask[i];q=test(mask);mask[i]=not mask[i]
                    if q<cost*(1-1e-13):cost=q;winner=i
                if winner is None:break
                v0=cost;mask[winner]=not mask[winner]
            if v0<v:best=mask;v=v0
        return test(best,True),test(empty,True)
    out={}
    for kind,N in [('ordinary',opole),('angular',{k:v['priced_rank'] for k,v in pole.items()})]:
        for name,u in [('supplied_duals',0),('one_prime',orig['fixed_prime_seconds_per_cubic_unit']),('rational_proxy',orig['exact_rational_seconds_per_cubic_unit'])]:
            v,d=model(N,u);out[kind+','+name]=v
    # Both maxima happen at the permitted nine-point histogram. Ignoring per-histogram caps
    # elsewhere enlarges the feasible set and is valid without identifying the selected rows.
    return dict(upper_on_high_rank_rows=high,complement_at_full_rank_budget=low,full_budget=total,
        paired_rank_four_phases=r4,rank_four_units=units,rank_four_geometry=geom,models=out,strict_direct=d,
        priced_scope='Rank 4 uses common external momentum sites and arbitrary admissible polarization products. Paths with the same denominators merge only after all local/tree numerators and their signed coefficients have been formed. The high-rank cap includes the lower absolute seeds and the possible inhomogeneous column.',
        seconds=perf_counter()-st)
if __name__=='__main__':print(json.dumps(calculate(),indent=2))

