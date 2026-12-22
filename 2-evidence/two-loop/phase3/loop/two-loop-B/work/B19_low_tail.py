"""Check that the rank-four tariff also absorbs every separate product with at most four fields."""
import argparse
from math import comb

from B18_flags import publish
from B19_price import a,b
from B19_compact_price import one
from B19_background_price import fixed20


def compute():
    units=a('A0021-price-pooled')['units'];co=b('B19-compact-price')
    maxrate=max(v['seconds'] for k,v in units.items() if sum(map(int,k.split(',')))<=4)
    # Fifteen labelled set partitions and at most three current species per block,
    # even allowing all nominally forbidden singletons and a separate period per read.
    bell=[1]
    for n in range(4):bell.append(sum(comb(n,j)*bell[j] for j in range(n+1)))
    graph=bell[4]*3**4*maxrate
    small={}
    for axes in (False,True):
        costs=[]
        for m in (2,3,4):
            for f in range(0,m+1,2):
                # No shared hard symbol at these arities; charge the empty setup to this reading.
                for proj in (False,True):
                    z=one(m,f,0,0,proj)
                    costs.append(((z['common_updates']+z['charged_updates'])*fixed20(m,axes),m,f,proj))
        # Choosing the better sphere representation separately for each histogram is allowed.
        pairs={(m,f):min(r[0] for r in costs if r[1:3]==(m,f)) for _,m,f,_ in costs}
        mx=max(pairs.values());cap=co['models']['explicit_rational_axes' if axes else 'preprojected']['maximum_lower_units_and_histogram'][0][0]
        assert mx<cap
        small[str(axes)]=dict(largest_complete_updates=mx,rank_four_maximum=cap)
    assert graph<1.0e6
    return dict(bell_four=bell[4],generic_unit_including_own_periods=maxrate,
                generic_low_graph_worker_seconds=graph,independent_full_background=small)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');v=p.parse_args()
    z=compute();publish('B19-low-tail.json',z,v.verify);print(z)
