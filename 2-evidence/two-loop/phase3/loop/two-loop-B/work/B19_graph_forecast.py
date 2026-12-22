"""Apply the two simultaneous hard/normal path screens on the hard quartets they certify."""
import argparse
from collections import defaultdict

import numpy as np
from B18_flags import publish
from B19_price import b
from B19_torus_price import calculate


def screens():
    out=defaultdict(list)
    for chart,stem in [('form','090'),('mixed','324-270')]:
        receipt=b(f'B19-hard-flow-{chart}-{stem}')
        assert receipt['chart']==chart
        for row in receipt['rows']:
            values=tuple(row['weights'])
            def select(labels,rank,values=values):
                return (labels[:,:len(values),0]==np.array(values)).all(axis=1)
            item=dict(outer=row['hist'],select=select,orbits=row['orbits'])
            for d in (1,2,3):out[chart,d].append(item)
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');v=p.parse_args()
    z=calculate(['metric','mixed','form'],screens(),True)
    prior=b('B19-final-price')
    for k,m in z['models'].items():assert m['seconds']<=prior['models'][k]['seconds']*(1+1e-13)
    assert z['direct']['seconds']<=prior['direct']['seconds'] and z['upper_raw_evaluations']==176202180
    publish('B19-charged-price.json',z,v.verify)
    print(z['models']['angular,supplied']['seconds'],z['direct']['seconds'])
