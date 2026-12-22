"""Shorter Laurent pole from the regular fixed-normal boost for each charged subtree."""
from collections import Counter
from fractions import Fraction as Q
from math import prod
from pathlib import Path
import argparse
import json
from B18_flags import WORK,publish
from B19_price import a

def bounds(h,i,j,x,y):
    # The weak singleton physical metric is e10 paired with one vector and contains at most one f4.
    wx=1 if x=='C' else 2;wy=1 if y=='C' or (h and not j) else 2
    return min(5,(8-i-j+wx+wy)//2)
def node_tariff(h,i,j,x,y,c):
    n=bounds(h,i,j,x,y);assert 1<=n<=5
    old=c['new'];num=c['by_reason'].get('regular first-chart polynomial interpolation',0)
    z=old-(6-n)*num;assert z>0
    return z,n,num
def lagrange(roots,zs,target,scale,K):
    count=len(zs)
    def mul(a,u):
        return [-u*z+(a[i-1] if i else 0) for i,z in enumerate(a)]
    def at0(points):
        v=[Q(1)]+[Q()]*(K-1)
        for t in points:v=mul(v,t)
        return v
    den=at0(roots)
    out=[]
    for i,v in enumerate(zs):
        rest=zs[:i]+zs[i+1:];num=at0(rest);y=[]
        for k in range(K):y.append((num[k]-sum(den[j]*y[k-j] for j in range(1,k+1)))/den[0])
        g=sum(t*target**(j-K) for j,t in enumerate(y))
        out.append(scale*v**K*prod(v-t for t in roots)*g/prod(v-t for t in rest))
    return out
def certificate():
    pr=a('A0021-principal-upper');ph=a('A0021-ranktwo-flow')
    base=Counter();new=Counter();hist=Counter();table=[];price0=price1=0.
    for lab,r in ph['raw_upper_detail'].items():
        h,i,j,x,y=lab.split(',');h,i,j=map(int,(h,i,j));k=r['local_hist']
        if i+j:
            c=pr['partition_price'][f'{i},{j}'];m,K,regular=node_tariff(h,i,j,x,y,c)
            before=c['new'];den=c['old']
        else:m=before=den=1;K=bounds(h,i,j,x,y);regular=0
        base[k]+=8*231*before;new[k]+=8*231*m;hist[K]+=regular
        val0=r['total']*before/den;val1=r['total']*m/den;price0+=val0;price1+=val1
        table.append(dict(key=lab,upper_on_z_pole=K,projected_regular_placements=regular,
                          first_chart_values=m,prior_first_chart_values=before,local_hist=k))
    assert sum(base.values())==291115440
    roots=sorted(Q(r) for r,k in pr['common_mass_poles'].items() for _ in range(k))
    K=5;zs=[Q(q[0]) for q in pr['regular_rows'][:42]];z0=Q(pr['target']);c=Q(pr['scale'])
    assert len(zs)==K+6+len(roots)==42
    weights=lagrange(roots,zs,z0,c,K);test=0
    for k in range(-K,6):
        assert sum(w*z**k for w,z in zip(weights,zs))==(c*z0**k if k<0 else 0);test+=1
    for u,m in Counter(roots).items():
        for e in range(1,m+1):
            assert sum(w/(z-u)**e for w,z in zip(weights,zs))==0;test+=1
    assert test==len(zs)
    return dict(prior_raw_local_values=sum(base.values()),new_raw_local_values=sum(new.values()),
                reduction=sum(base.values())-sum(new.values()),all_graph_upper_before_portfolio=price1,
                prior_all_graph_upper=price0,counts_by_local_hist=dict(new),local_pole_ceilings=table,
                regular_first_chart_interpolations_by_pole=dict(hist),new_ordinary_pairs=42,
                all_common_moment_checks=test,nodes=list(map(str,zs)),weights=list(map(str,weights)))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');v=p.parse_args()
    z=certificate();publish('B19-upper-price.json',z,v.verify)
    print(z['new_raw_local_values'],z['reduction'],z['all_graph_upper_before_portfolio'],z['new_ordinary_pairs'])
