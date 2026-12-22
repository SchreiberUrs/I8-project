"""Exact constant compression of the two charged waves for an upper with one external metric."""
import argparse
from collections import Counter
from fractions import Fraction as Q

import numpy as np

from B18_flags import publish
from B19_price import a
from B19_upper_price import node_tariff


def clean(table):
    return {k:v for k,v in table.items() if v}


def combination(terms):
    out=Counter()
    for c,row in terms:
        for k,v in row.items():
            out[k]+=c*v
    return clean(out)


def tensor(terms):
    out=Counter()
    for c,L,R in terms:
        for i,x in L.items():
            for j,y in R.items():
                out[i,j]+=c*x*y
    return clean(out)


def compress(strong,weak,weights):
    assert len(set(weights))==1
    c=Q(-5,6);u=weights[0]
    assert weak[2]==combination([(c,weak[1])]) and weak[3]==weak[1]
    assert any(weak[0].get(i,0)*weak[1].get(j,0)!=weak[0].get(j,0)*weak[1].get(i,0)
               for i in weak[0] for j in weak[1])
    before=tensor(zip(weights,strong,weak))
    after=tensor([(u,strong[0],weak[0]),(u,combination([(1,strong[1]),(c,strong[2]),(1,strong[3])]),weak[1])])
    assert before==after and before
    return len(before)


def upper(keys):
    pos={k:i for i,k in enumerate(keys)}
    values=np.zeros((2,len(keys)));counts=np.zeros(values.shape,dtype='int64')
    ordinary=a('A0021-principal-upper')['partition_price']
    for label,rec in a('A0021-ranktwo-flow')['raw_upper_detail'].items():
        h,i,j,x,y=label.split(',');h,i,j=map(int,(h,i,j))
        idx=h,pos[rec['local_hist']];axes=(8,4)[h]
        if i+j:
            row=ordinary[f'{i},{j}'];assert row['partitions']==rec['subtree_partitions']
            nodes=node_tariff(h,i,j,x,y,row)[0]
            cost=rec['total']*(nodes/row['old'])*(axes/8)
        else:
            nodes=1
            # The historical bare tariff prices a signed sum and exploits its own zeros.
            cost=rec['total']
        counts[idx]+=231*axes*nodes;values[idx]+=cost
    assert counts.sum()==176202180
    return values,counts


def certificate():
    from B19_upper_jet import site
    raw=a('A0012-onepoint-contact')['charged']
    supports=[]
    for orient in range(2):
        az=[r for r in raw if r['orientation']==orient]
        weights=[Q(r['trace_over_lift_volume']) for r in az]
        F=[{int(k):Q(x) for k,x in r['charged_C']} for r in az]
        H=[{k:Q(x) for k,x in r['physical']['H']} for r in az]
        rawsize=compress(F,H,weights)
        states=[site(0,i) for i in range(4*orient,4*orient+4)]
        assert all(z[0]==states[0][0] and z[1][:8]==states[0][1][:8] for z in states)
        # The equality here is over the entire polynomial ring, prior to truncating to a jet.
        weight=[int(1)]*4
        strong=[z[1][z[4]] for z in states];weak=[z[2] for z in states]
        from flint import fmpq
        weak2={i:fmpq(-5,6)*p for i,p in weak[1].items()}
        assert weak2==weak[2] and weak[3]==weak[1]
        s1=combination([(1,strong[1]),(fmpq(-5,6),strong[2]),(1,strong[3])])
        poly0=tensor(zip(weight,strong,weak))
        assert poly0==tensor([(1,strong[0],weak[0]),(1,s1,weak[1])])
        supports.append(dict(orientation=orient,trace_weight=str(weights[0]),raw_tensor_entries=rawsize,
                             entire_polynomial_tensor_entries=len(poly0)))
    keys=list(a('A0021-price-pooled')['units'])
    vals,counts=upper(keys)
    return dict(orientations=supports,axis_relation=['H0','H1','-5/6 H1','H1'],
                counts_by_outer=counts.sum(axis=1).tolist(),cost_by_outer_before_interpolation=vals.sum(axis=1).tolist(),
                total_raw=int(counts.sum()),all_graph_cost_before_interpolation=float(vals.sum()),
                signed_bare_cost_preserved={k:r['total'] for k,r in a('A0021-ranktwo-flow')['raw_upper_detail'].items()
                                            if k.split(',')[1:3]==['0','0']})


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');v=p.parse_args()
    z=certificate();publish('B19-upper-axes.json',z,v.verify)
    print(z['orientations'],z['counts_by_outer'],z['all_graph_cost_before_interpolation'])
