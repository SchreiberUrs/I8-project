"""Group the closed angular calibration rows on common hard backgrounds and momentum curves."""
from collections import Counter,defaultdict
from pathlib import Path
import argparse
import json
from B18_flags import WORK,conjugate,publish,two_by_two


def read(name):
    return json.loads((WORK/name).read_bytes())


def site_bounds():
    data=read('B18-capacity-eight.json')
    tail={r:Counter() for r in range(4,9)}
    # Keep every allowed connected Spin(4) output type, even if the internal or
    # disconnected restriction would exclude some. A copy and a transverse spin
    # can be tested simultaneously with all other copies at the same momenta.
    graded=defaultdict(Counter)
    rough=defaultdict(Counter)
    for n,j,A,mu,nu,cross,fixed,L,I,dim in data['positive_sectors']:
        for r,m in tail.items():
            if len(nu)>r-4:
                m[n]+=dim
        for q in range(4):
            if len(nu)>q:
                continue
            for v,w,m in two_by_two(conjugate(tuple(nu))):
                block=(A,tuple(mu),v[0]-v[1],w[0]-w[1])
                graded[n,j,q][block]+=L*m
        # An elementary alternative uses every external transverse tensor
        # coordinate separately before decomposing to its two SU(2) highest weights.
        from B18_characters import scalar_dim
        rough[n,j][A,tuple(mu)]+=L*scalar_dim(tuple(nu),4)
    roofs={}
    for n in range(5,10):
        tab={q:[max(graded[n,j,q].values(),default=0) for j in range(5)] for q in range(4)}
        # A partial-jet schedule may be constructed independently for each
        # rank ceiling. Its disjoint union proves all nested rank budgets at once.
        # At rank q>0 spend only on positive j whose new normal shapes have
        # exactly q rows. Once lower-q first-jet tests have been included,
        # independent coefficients of the new shapes remain distinguishable.
        # The conservative count below uses ALL shapes of length <=q anyway.
        tiers={}
        maxima=0
        for q in range(1,4):
            cols=[tab[q][j] if any(row[0]==n and row[1]==j and len(row[4])==q for row in data['positive_sectors']) else 0
                  for j in range(1,5)]
            # For ordered finite differences, use the same generic curves for
            # the different orders. A curve used at order j needs j off-centre
            # nodes plus its common four-plane centre.
            depth=[max(cols[j-1:],default=0) for j in range(1,5)]
            tiers[q]={'curves_by_derivative_1_to_4':cols,'nested_node_counts':depth,
                      'off_centre_tuples':sum(depth),'distinct_curves':max(cols,default=0)}
            maxima=max(maxima,max(cols,default=0))
        roofs[n]={'zero_grade_sites':tab[0][0], 'hard_backgrounds_suffice':max(tab[0][0],maxima),
                  'all_types_per_component_by_normal_rank':tab,'nonzero_jet_schedule':tiers,
                  'unbranched_component_upper':[max(rough[n,j].values(),default=0) for j in range(5)]}
    tails={k:{str(n):v[n] for n in range(5,10)} for k,v in tail.items()}
    assert sum(tail[5].values())==279279 and sum(tail[6].values())==4483 and not tail[7]
    return {'eight_plane_projected_kernel_by_rank_and_arity':tails,'sites':roofs,
            'total_projected_tails':{r:sum(v.values()) for r,v in tail.items()}}


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--verify',action='store_true');o=ap.parse_args()
    v=site_bounds();publish('B19-sites.json',v,o.verify)
    for n,z in v['sites'].items():
        print(n,z['hard_backgrounds_suffice'],[x['off_centre_tuples'] for x in z['nonzero_jet_schedule'].values()],
              [x['curves_by_derivative_1_to_4'] for x in z['nonzero_jet_schedule'].values()])

