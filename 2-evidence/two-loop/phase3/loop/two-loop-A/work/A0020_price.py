"""Elementary support and graph inventories for ordinary compatible primitives."""
from time import perf_counter
from math import prod
import json,sys
import physical_gravitino_cut
import numpy as np
from A0019_primitive_price import load,key,regular_hist,unaltered,controls

def calculate(mode):
    weighted=mode.endswith('_weight');mode=mode.removesuffix('_weight')
    requested=mode;refined=mode.startswith('final')
    if refined:mode='gale'+mode[5:]
    threshold={'raw4':5,'raw3':4,'stationary':3,'gale':3,'gale31':3,'gale_ct':3}[mode]
    D=load('A0019-primitive-price-scalar');raw=D['closed_contact_caps']
    con,tw=[load('A0020-soft-hard-'+a)['by_grade'] for a in ('connected','twist')]
    cap={n:raw[str(n)] if n<threshold else (con[str(n)]+tw[str(n)])//2 if n>=4 else 0 for n in range(2,10)}
    if mode in ('stationary','gale','gale31','gale_ct'):cap[2]=0
    if mode.startswith('gale'):
        new=load('A0020-gale-rank')['by_grade']
        cap.update({n:min(cap[n],new[str(n)]) for n in range(4,10)})
        cap[5]=min(cap[5],7)
    if refined:
        result=load('A0020-closed-caps')
        cap.update({int(k):v for k,v in result['absolute_closed_caps'].items()})
    S=sum(cap.values())+1
    upper=load('A0020-neutral-recoil' if mode=='gale' else 'A0020-cayley')['elementary_upper']
    eight={tuple(x[:3]):x[3] for x in load('A0019-bose-eight')['rows']}
    full=load('A0012-plane-action-dims')['by_histogram']
    units=D['per_local_vertex_price'];T=[tuple(map(int,k.split(','))) for k in units];keys=list(units)
    rates=np.array(list(units.values()),dtype=float)
    def placed(x):
        return {x:1} if sum(x)<threshold else unaltered(x,sum(x)-threshold+1,False)
    tops=[placed(x) for x in ((0,10,0),(1,9,0))]
    hi=np.array([[upper//2*y.get(k,0) for k in T] for y in tops],dtype=np.int64)
    if mode=='gale':
        neutral=load('A0020-neutral-price')
        hi=np.array([[upper//2*neutral['histograms'][str(h)]['placements'].get(k,0) for k in keys] for h in (0,1)],dtype=np.int64)
        for h in (0,1):
            hi[h,T.index((h,10-h,0))]=neutral['raw_top_per_type']
    ctrows=None
    if mode=='gale_ct':
        ct=load('A0020-laurent-upper')
        hi=np.array([[x.get(k,0) for k in keys] for x in ct['upper_raw_by_hist']],dtype=np.int64)
        upper=ct['raw_decavalent'];ctrows=ct['raw_lower']
    rows=[];caps=[];ops=[]
    for n in range(2,10):
        if n<5 and not(n<threshold and cap[n]):continue
        for x in regular_hist(n):
            if n>=5 and (x[0]<4 or not eight[(x[0]-4,x[1],x[2])]):continue
            rank=full[key(x)] if n<=4 else eight[(x[0]-4,x[1],x[2])]+1+sum(cap[j] for j in range(2,n))
            y=placed(x);rows.append(x);caps.append(min(S,rank));ops.append([y.get(k,0) for k in T])
    groups=None;charges=None
    if weighted:
        patterns=load('A0020-weighted-trees')['rows'];names={key(x):(x,v) for x,v in zip(rows,caps)}
        rows=[];caps=[];ops=[];charges=[];group_ids={}
        for k,q,placed_counts in patterns:
            if k not in names:continue
            x,cap0=names[k]
            group_ids.setdefault(k,[]).append(len(rows));rows.append(x);caps.append(cap0);charges.append(q)
            ops.append([placed_counts.get(k0,0) for k0 in keys])
        groups=[np.array(v,dtype=np.int64) for v in group_ids.values()]
    ops=np.asarray(ops,dtype=np.int64);caps=np.asarray(caps,dtype=np.int64)
    per=ops*rates[None,:];high=hi*rates[None,:]
    pole=load('A0013-pole-price')['histogram']
    od={key((h,c,s)):pole[key((h,c,s))]['priced_rank']+(f if h+c+s<5 and c else w)
        for h,c,s,f,w in load('A0013-pole-dimensions_ambient')['rows']}
    costs=load('A0012-price')
    def allocation(score):
        if groups is None:ix=np.argsort(-score,kind='stable')
        else:
            idx=np.array([g[np.argmax(score[g])] for g in groups],dtype=np.int64)
            ix=idx[np.argsort(-score[idx],kind='stable')]
        cum=np.cumsum(caps[ix])
        num=np.minimum(caps[ix],np.maximum(S-(cum-caps[ix]),0))
        counts=np.zeros_like(caps);counts[ix]=num
        return float(np.dot(counts,score)),counts
    def fmt(counts):
        return [[key(x),int(v),*([charges[i]] if weighted else [])] for i,(x,v) in enumerate(zip(rows,counts)) if v]
    def terms(mask,counts,tomo):
        d=(~mask)[None,:];lo=counts[:,None]*per*d;up=high*d
        lis=np.unravel_index(lo.argmax(),lo.shape);uis=np.unravel_index(up.argmax(),up.shape)
        iq=int(np.argmax(tomo));lrow=lo.sum(axis=1);ix=int(lrow.argmax())
        itypes=np.concatenate((lo,up)).sum(axis=0)+tomo;i=int(itypes.argmax())
        return dict(largest_outer=[key(rows[ix]),int(counts[ix]),float(lrow[ix])],
            largest_lower_cell=[key(rows[lis[0]]),keys[lis[1]],int(ops[lis]),int(counts[lis[0]]),float(lo[lis])],
            largest_upper_cell=[['0,10,0','1,9,0'][uis[0]],keys[uis[1]],int(hi[uis]),float(up[uis])],
            largest_tomography_cell=[keys[iq],float(tomo[iq])],
            largest_inserted_histogram_aggregate=[keys[i],float(itypes[i])])
    models={}
    for label,N in [('ordinary',od),('angular',{k:v['priced_rank'] for k,v in pole.items()})]:
        for name,coef in [('supplied_duals',0),('one_prime',costs['fixed_prime_seconds_per_cubic_unit']),('rational_proxy',costs['exact_rational_seconds_per_cubic_unit'])]:
            allow=[i for i,k in enumerate(keys) if k in N]
            charge=np.array([N[k]*u+coef*N[k]**3 if k in N else 0 for k,u in zip(keys,rates)])
            def score(mask):
                a,counts=allocation(per[:,~mask].sum(axis=1))
                b=float(high[:,~mask].sum());c=float(charge[mask].sum())
                return a+b+c,(a,b,c),counts
            zero=np.zeros(len(T),dtype=bool)
            heur=np.array([i in allow and charge[i]<high[:,i].sum()+S*per[:,i].max() for i in range(len(T))])
            best=None
            for start in (zero,heur):
                mask=start.copy();v=score(mask)[0]
                while True:
                    win=v;idx=None
                    for i in allow:
                        mask[i]=not mask[i];cost=score(mask)[0];mask[i]=not mask[i]
                        if cost<win*(1-1e-13):win=cost;idx=i
                    if idx is None:break
                    mask[idx]=not mask[idx];v=win
                if best is None or v<best[0]:best=(v,mask.copy())
            v,mask=best;t,sub,counts=score(mask)
            models[label+','+name]=dict(seconds=v,lower_direct=sub[0],upper_direct=sub[1],tomography_with_interpolation=sub[2],
                interpolation=float(sum(coef*N[k]**3 for k,q in zip(keys,mask) if q)),interpolated={k:N[k] for k,q in zip(keys,mask) if q},
                worst_allocation=fmt(counts),**terms(mask,counts,charge*mask))
    low,counts=allocation(per.sum(axis=1));direct=low+float(high.sum())
    return dict(mode=requested+("_weight" if weighted else ""),lower=S,upper=upper,total=S+upper,closed_caps=cap,**(dict(upper_raw_lower_constituents=ctrows,total_mixed_dictionary=S+upper+ctrows) if ctrows is not None else {}),strict_direct=direct,upper_direct=float(high.sum()),
        strict_direct_allocation=fmt(counts),strict_terms=terms(zero,counts,np.zeros_like(charge)),models=models,
        eight_byte_square=8*S**2,lower_one_prime_dense=costs['fixed_prime_seconds_per_cubic_unit']*S**3,
        lower_rational_dense=costs['exact_rational_seconds_per_cubic_unit']*S**3)
def main():
    st=perf_counter();controls();result=calculate(sys.argv[1]);result['seconds']=perf_counter()-st
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
