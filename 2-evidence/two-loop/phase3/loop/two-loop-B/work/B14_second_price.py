"""Price the ordinary primitive library and test Euler cancellation at a singular rigid recoil."""
from fractions import Fraction as Q
from pathlib import Path
from time import process_time_ns
import argparse
import json
import numpy as np
from B14_price import joins,closes

ROOT=Path(__file__).resolve().parent


def recoil():
    E=np.eye(9,dtype=object)
    for i in range(9):
        for j in range(9):
            E[i,j]=Q(E[i,j])
    metric=E[[4,5,6,7,0,1,2,3,8]]
    assert np.array_equal(metric@metric,E)
    pair=lambda a,b:a@metric@b
    # At all these rational parameters the three pairs and total current are nonexceptional.
    samples=[Q(i,13) for i in range(1,18)]+[Q(-2,13),Q(-3,13)]
    source=E[4];tester=E[5]
    for t in samples:
        k=E[0]
        p=E[1]+t*E[4]
        spectator=-E[0]-E[1]+t*(E[2]+E[6]+E[4]-E[5])+t*t*E[4]
        q=-(k+p+spectator)
        assert all(pair(z,z)==0 for z in (k,p,spectator))
        pair_masses=[2*pair(a,b) for a,b in ((k,p),(k,spectator),(p,spectator))]
        assert pair_masses==[2*t,2*t+2*t*t,-4*t] and pair(q,q)==2*t*t
        P=k+p
        a,b=metric@k,metric@p
        stress=np.outer(a,b)+np.outer(b,a)-metric*pair(k,p)
        assert not any(P@stress)
        trace=np.trace(metric@stress)
        h=-(stress-metric*(trace/7))/(2*t)
        barred=h-metric*(np.trace(metric@h)/2)
        assert not any(P@barred)
        linear_E=2*t*barred
        assert np.array_equal(linear_E,-stress)
        assert source@stress@tester==1 and source@h@tester==-1/(2*t)
        assert source@linear_E@tester==-1
    return {'t_denominator':13,'regular_rational_parameters_checked':len(samples),
            'proper_two_body_masses':['2t','2t+2t^2','-4t'],'primary_momentum_squared':'2t^2',
            'marked_metric_response':'-1/(2t)','bare_nonlinear_Euler_constant':1,
            'dressed_linear_Euler_constant':-1,'sum_of_constant_terms':0,
            'identity':'P^2 bar(h)=-T for transverse scalar stress in nine-dimensional Einstein frame'}


def certificate():
    t=process_time_ns()
    source=json.loads((ROOT/'B14-second-circle.json').read_bytes())
    rates=json.loads((ROOT/'B14-price.json').read_bytes())['tensor_payload_benchmarks']
    rows=source['rows']
    all_rows=sum(row['action'] for row in rows)
    assert all_rows==source['totals']['action']
    total=sum(row['action']*(joins(row['total_slots'],3)+joins(row['total_slots']+1,3)) for row in rows)
    terms=sum(row['action']*(closes(row['total_slots'],3)+closes(row['total_slots']+1,3)) for row in rows)
    prices={str(r['dimension']):str(Q(total*r['CPU_ns_per_product'],86400*10**9))
            for r in rates if r['dimension'] in (165,352,583)}
    return {'action_through_nine_fields':all_rows-rows[-1]['action'],'action_through_ten_fields':all_rows,
            'one_eight_byte_word_per_coefficient_bytes':8*all_rows,
            'all_ordinary_plus_directed_soft_joins':total,'all_ordinary_plus_directed_soft_terminals':terms,
            'dense_no_sharing_matrix_CPU_days':prices,
            'largest_eleven_label_583_product_CPU_hours':str(Q(joins(11,3)*rates[-1]['CPU_ns_per_product'],3600*10**9)),
            'scope':'reference dense massive trace only, excluding local lower transport and calibration',
            'stationary_recoil':recoil(),'CPU_ns':process_time_ns()-t}


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--verify',action='store_true')
    a=parser.parse_args()
    z=certificate()
    p=ROOT/'B14-second-price.json'
    if a.verify:
        old=json.loads(p.read_bytes())
        assert {k:v for k,v in z.items() if k!='CPU_ns'}=={k:v for k,v in old.items() if k!='CPU_ns'}
        print('Replayed second-circle price and rational Euler recoil.',flush=True)
    else:
        p.write_bytes((json.dumps(z,sort_keys=True,indent=2)+'\n').encode())
        print(json.dumps(z),flush=True)
