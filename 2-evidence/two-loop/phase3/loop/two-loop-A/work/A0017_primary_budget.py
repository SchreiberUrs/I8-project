"""Necessary r-degrees in the common-cone projection on primary component probes."""
from itertools import product
from pathlib import Path
import json


def source_counts():
    free=json.loads((Path(__file__).parent/'A0016-finite-koszul.json').read_bytes())
    grades=free['cohomology_dimensions_as_rational_upper_bounds']
    assert free['rational_bidegrees_forced_by_Euler']
    assert [g for g in grades if g[0] in (2,3)]==[[2,2,66],[2,3,32],[3,3,231],[3,4,352]]
    summary={}
    for n in range(1,12):
        rules=[]
        for m in range(46):
            # Even at arbitrary conversion count the ordinary loop normal
            # directions still need eighteen. Taking zero extra theta pairs
            # and the lowest ghost and field grades is most favorable.
            non_tangent=n+3+m-18
            good=[]
            for k in range(min(m,22)+1):
                outside=n+3+2*m-k-18
                good.append(non_tangent>=0 and 3*n-1-outside<=10+k)
            if any(good):rules.append(m)
        assert min(rules)==max(15-n,n+2)
        summary[n]=min(rules)
    assert min(summary.values())==9 and all(v>6 for v in summary.values())
    # n total primary and physical slots, c three-forms, f gravitini.
    hist=[]
    for n in (8,9,10,11):
        for c in range(n):
            for f in range(n-c):
                for spin in (0,1):
                    delta=spin+f
                    options=[(m,u) for m,u in product(range(40),range(15))
                             if m>=15-n and m>=n+2+(delta+1)//2+u
                             and m+2*u>=n+4+c]
                    m=min(a for a,u in options)
                    hist.append((n,c,f,spin,m))
    assert next(m for n,c,f,s,m in hist if (n,c,f,s)==(11,9,1,1))==18
    collapsed=[sum(1 for n,c,f,s,m in hist if n==j and m>15) for j in (8,9,10,11)]
    return dict(minimum_raw_r_by_arity_ignoring_Y=summary,
                arities_for_joint_best_bound=[n for n,m in summary.items() if m==9],
                minimal_common_cone_raw_r=9,unconverted_six_angular_lower_primary_probes=0,
                histogram_count_for_arities_8_to_11=len(hist),
                excluded_histograms_by_arity_8_to_11=collapsed,
                sampled_A12_upper_raw_r_minimum=18)


def pentagon():
    # Physical amplitude (no Ward r). Five external three-forms.
    possible=[]
    for m,u in product(range(20),range(8)):
        if m>=5+u and m+2*u>=10:
            possible.append((m,u))
    assert min(m for m,u in possible)==7
    assert min(m for m,u in possible if u==0)==10
    assert [u for m,u in possible if m==7]==[2]
    return dict(minimum_raw_r=7,theta_pairs_at_threshold=[2],
                minimum_raw_r_for_five_leading_C_inputs=10,
                detects_physical_pentagon_amplitude=False)


if __name__=='__main__':
    print(json.dumps(dict(connected_two_loop_Ward_primary_source=source_counts(),
                          unmarked_one_loop_five_form_amplitude=pentagon()),indent=2))
