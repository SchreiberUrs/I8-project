"""Rank-limited species inventory and a portfolio of interpolation choices."""
from time import perf_counter
import json
import sys
import physical_gravitino_cut
import numpy as np
from A0019_primitive_price import load,key,regular_hist,unaltered,controls
def main():
    st=perf_counter();controls()
    D=load('A0019-primitive-price-scalar')
    S=D['lower_rows'];low=D['closed_contact_caps'];top=D['elementary_upper']
    eight=load('A0019-four-scalar-eight')
    symmetry='symmetric' in sys.argv[1:]
    if symmetry:
        connected=load('A0019-symmetric-nine')
        reflected=load('A0019-symmetric-twist')
        for a,b in zip(connected['rows'],reflected['rows']):
            assert a[:3]==b[:3] and abs(b[3])<=a[3] and (a[3]+b[3])%2==0
        low=dict(low)
        for n in range(6,10):
            k=str(n);low[k]=(connected['by_grade'][k]+reflected['by_grade'][k])//2
        S=1+sum(low.values())
        eight=load('A0019-bose-eight')
    sized={tuple(a[:3]):a[3] for a in eight['rows']}
    units=D['per_local_vertex_price']
    T=[tuple(map(int,k.split(','))) for k in units];keys=list(units);rates=np.array(list(units.values()))
    ndata=load('A0012-plane-action-dims')['by_histogram']
    cap=[];rows=[];ops=[]
    for n in range(2,10):
        prior=1+sum(low[str(i)] for i in range(2,n))
        for x in regular_hist(n):
            if n>=5 and (x[0]<4 or not sized[(x[0]-4,x[1],x[2])]):continue
            rank=ndata[key(x)] if n<=4 else sized[(x[0]-4,x[1],x[2])]+prior
            row=unaltered(x,n-4,False) if n>=5 else {x:1}
            rows.append(x);cap.append(min(S,rank));ops.append([row.get(k,0) for k in T])
    caps=np.array(cap,dtype=np.float64);per=np.asarray(ops,dtype=np.float64)*rates[None,:]
    upper=np.array([D['upper_by_inserted_vertex'][k] for k in keys])*rates
    pole=load('A0013-pole-price')['histogram']
    od={key((h,c,s)):pole[key((h,c,s))]['priced_rank']+(f if h+c+s<5 and c else w)
        for h,c,s,f,w in load('A0013-pole-dimensions_ambient')['rows']}
    costs=load('A0012-price')
    def allocation(score):
        ix=np.argsort(-score,kind='stable');cum=np.cumsum(caps[ix])
        num=np.minimum(caps[ix],np.maximum(S-(cum-caps[ix]),0))
        return float(np.dot(num,score[ix])),[[key(rows[i]),int(v)] for i,v in zip(ix,num) if v]
    models={}
    for mode,N in [('ordinary',od),('angular',{k:v['priced_rank'] for k,v in pole.items()})]:
        for label,coef in [('supplied_duals',0),('one_prime',costs['fixed_prime_seconds_per_cubic_unit']),('rational_proxy',costs['exact_rational_seconds_per_cubic_unit'])]:
            allow=[i for i,k in enumerate(keys) if k in N]
            price=np.array([N[k]*u+coef*N[k]**3 if k in N else 0 for k,u in zip(keys,rates)])
            def score(mask):
                ls=per[:,~mask].sum(axis=1);a,pr=allocation(ls)
                u=float(upper[~mask].sum());q=float(price[mask].sum())
                return a+u+q,(a,u,q),pr
            zero=np.zeros(len(T),dtype=bool)
            heur=np.array([i in allow and price[i]<upper[i]+S*per[:,i].max() for i in range(len(T))])
            best=None
            for ini in (zero,heur):
                mask=ini.copy();v=score(mask)[0];steps=0
                while True:
                    win=v;index=None
                    for i in allow:
                        mask[i]=not mask[i];c=score(mask)[0];mask[i]=not mask[i]
                        if c<win*(1-1e-13):win=c;index=i
                    if index is None:break
                    mask[index]=not mask[index];v=win;steps+=1
                if best is None or v<best[0]:best=(v,mask.copy(),steps)
            v,mask,steps=best;t,sub,pr=score(mask)
            models[mode+','+label]=dict(seconds=v,lower_direct=sub[0],upper_direct=sub[1],tomography_and_interpolation=sub[2],
                accepted_flips=steps,interpolated=[k for k,q in zip(keys,mask) if q],worst_direct_allocation=pr)
    direct,raw=allocation(per.sum(axis=1));direct+=upper.sum()
    print(json.dumps(dict(elementary_lower=S,elementary_upper=top,total=S+top,
        cap_by_actual_external_species={key(k):n for k,n in zip(rows,cap)},
        strict_direct_seconds=direct,strict_direct_worst=raw,models=models,
        eight_byte_classical_square=8*S*S,seconds=perf_counter()-st,**(dict(closed_contact_caps=low,
            lower_one_prime_dense_proxy=costs['fixed_prime_seconds_per_cubic_unit']*S**3,
            lower_rational_dense_proxy=costs['exact_rational_seconds_per_cubic_unit']*S**3) if symmetry else {})),indent=2))
if __name__=='__main__':main()
