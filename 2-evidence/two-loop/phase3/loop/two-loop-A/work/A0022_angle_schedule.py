"""Price in order of marginal cost with simultaneous normal-weight and momentum-rank kernel bounds."""
from collections import Counter
from math import inf
from pathlib import Path
from time import perf_counter
import json,sys
from A0013_angular_transfer import controls
from A0019_primitive_price import load
from A0022_all_normal import B
ROOT=Path(__file__).resolve().parent
def data():
    old=load('A0022-support');pr=load('A0022-three-parity')['rows'];rec=old['per_arity']
    r4=load('A0021-lowrank')['rows'];sph=load('A0022-high-weight');sp={tuple(mu):q for mu,q in sph['spinor_shapes']}
    C={(n,m,tuple(mu)):(D,pk,bl) for n,m,mu,D,pk,bl in old['even_label_kernel']}
    A=load('A0022-angular-grades')['rows'];types=sph['spherical_types']
    for n,v in rec.items():
        intr=pr[n]['below_boost']['12']
        v['new_total']=min(v['new_total'],v['three_plane_restriction_kernel_with_jets']+intr)
    def ceiling(stage,details=False):
        # Every included pair covers all smaller ranks through its own. A full-rank choice may specialize.
        u=[min((w for r,w,t in stage if r>=q and not t),default=12) for q in range(3,8)]
        def survives(a,b,q):return all(r<q or w>a or w+t>a+b for r,w,t in stage)
        by={};abs_={}
        for n in range(4,10):
            v=rec[str(n)];b=0
            for nn,m,mu,L,I,S,orig,sing in r4:
                if n!=nn:continue
                mu=tuple(mu);D,pk,blind=C[n,m,mu];co=sp[mu]
                def graded(q):
                    if not any(r>=q for r,w,t in stage):return I
                    return min(I,sum(z for (a,bb),z in zip(types,co) if survives(a,bb,q)))
                I3=graded(3);I4=graded(4);assert S<=I3<=I4
                b+=min(orig,L*I4,D*I4+(L-D)*I3,blind+L*(I3-S))
            val=min(v['new_total'],b+v['positive_jets'],v['three_plane_restriction_kernel_with_jets']+sum(t for a,bb,D,trace,t in pr[str(n)]['spherical_and_twined'] if not a%2 and survives(a,bb,3)))
            if u[0]==2:val=min(val,v['above_three'])
            if u[1]==2:val=min(val,v['above_four'])
            if u[2]==2:val=min(val,v['above_five'])
            abs_[n]=val
        for n,l,m,z in A:
            if all(t or r<4+l or w>m for r,w,t in stage):by[n]=by.get(n,0)+z
        val=min(1+sum(abs_.values()),sum(by.values()))
        return (val,abs_,by) if details else val
    return rec,ceiling
def main():
    st=perf_counter();controls();ref=load('A0022-price-joint1');R,ceiling=data();boost=load('A0022-boost-reprice')
    variants={};Bf=json.loads((B/'B19-delivery-price.json').read_bytes());legs=json.loads((B/'B19-dressed-price.json').read_bytes())['rank_details']
    for name,mod in [('angular','supplied'),('direct',None),('one_prime','one_prime'),('rational','rational_proxy')]:
        mx={(int(v['rank']),int(v['boost'])):v for k,v in boost['best'].items() if k.endswith(','+name)}
        old=Bf['models'][mod] if mod else Bf['fully_direct']
        # For non-identical fitted masks, the direct higher-weight table is a valid ceiling.
        if mod and old['fitted']!=json.loads((B/'B19-final-price.json').read_bytes())['models']['angular,'+mod]['fitted']:
            mx={(int(v['rank']),int(v['boost'])):v for k,v in boost['best'].items() if k.endswith(',direct')}
        for r,(p0,v) in enumerate(zip(old['whole_row_ceilings'],legs),3):
            mx[r,2]=dict(rank=r,per_row=p0,boost=2,chart=v['chart'],outer=v['outer'],source='B19 all mergers/whole-chart envelope')
        for flag in ('ordinary','boost','double'):
            options={(r,w,0):v for (r,w),v in mx.items()}
            if flag=='double':
                for d in (2,3):
                    for v in load('A0022-angle-price-'+str(d))['rows']:
                        if v['model']!='direct':continue
                        w,t=divmod(v['boost'],100);key=v['rank'],w,t
                        if key not in options or options[key]['per_row']>v['per_row']:options[key]=v
            opts=[];allr=range(3,8)
            for (r,w,t),v in options.items():
                if flag=='ordinary' and w!=2:continue
                # All ordinary locations at smaller ranks are available for this weight. Retain the worst actual tariff.
                value=max(options[k,w,t]['per_row'] for k in allr if k<=r)
                opts.append((value,r,w,t,v))
            opts.sort(key=lambda z:(z[0],z[1],-z[2]));seen=[];levels=[];total=ceiling([]);cap=total;lower=0.
            for p,r,w,t,v in opts:
                seen.append((r,w,t));c=ceiling(seen)
                assert c<=cap
                if c<cap:
                    levels.append(dict(rank=r,boost=w,second=t,per_row=p,maximum_outer=v['outer'],quartet=v['chart'],remaining=c,
                         rows_at_full_budget=cap-c,cell=(cap-c)*p));lower+=(cap-c)*p
                cap=c
                if not c:break
            assert not cap
            val=lower+old['upper']+old['tomography']+sum(ref['period_setup'])
            variants[name+','+flag]=dict(seconds=val,lower=lower,upper=old['upper'],tomography=old['tomography'],
                rank_and_weight_steps=levels,total_support=total)
    examples={}
    for r in (3,4,5,6,7):
        for w in (2,4,6):examples[f'{r},{w}']=ceiling([(r,w,0)])
    print(json.dumps(dict(per_arity=R,total=ceiling([]),single_threshold_kernel_caps=examples,results=variants,
        period_setup=ref['period_setup'],seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
