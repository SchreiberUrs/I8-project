"""Charge every compulsory elementary reading on the static A12/A19 direct graph tariff.

Only the word counts and the algebraic optima are exact. A measured seconds-per-word
tariff is encoded as a rational decimal; timings are forecasts, not complexity bounds.
"""
from fractions import Fraction as Q
from pathlib import Path
import argparse
import json
import sys

ROOT=Path(__file__).resolve().parent
A=ROOT.parents[1]/'two-loop-A'/'work'
sys.path.insert(0,str(A))
from A0012_ordinary_species import inverse,unpack


def load(where,name):
    return json.loads((where/name).read_bytes(),parse_float=Q)


def tariffs():
    bare=unpack(inverse('HCS','P')[1][1])
    spec=load(A,'A0012-ordinary-species.json')['census']
    rates=load(A,'A0012-price.json')['rates_by_even_bin']
    grouped=load(A,'A0012-grouped-price.json')['grouped_rate']
    price={};word_inventory={}
    for k,rows in spec.items():
        x=tuple(map(int,k.split(',')));n=sum(x);ev=str(max(4,n+n%2))
        words=[0,0,0]
        for edges,a,b in rows:
            f=bare.get((*x,edges),0) if edges>3 else 0
            for i,v in enumerate((a-12*f,6*b-6*f,3*f)):words[i]+=v
        assert min(words)>=0
        word_inventory[x]=words
        price[x]=sum(v*r for v,r in zip(words,rates[ev]+[grouped[ev]]))
    a19=load(A,'A0019-primitive-price.json')['per_local_vertex_price']
    assert all(abs(price[tuple(map(int,k.split(',')))]-v)<=max(Q(1,10**6),abs(v)/10**13) for k,v in a19.items())
    return price,word_inventory


def return_types(h,c,f):
    out={(h+1,c,f-1):f,(h,c+1,f-1):f}
    if h:out[h-1,c,f+1]=h
    if c:out[h,c-1,f+1]=c
    return out


def certificate():
    prices,word=tariffs()
    A19=load(A,'A0019-symmetric-price.json')
    ref=A19['models']['angular,supplied_duals']['seconds']
    pricestr=lambda sec:{'seconds_exact_at_tariffs':str(sec),'worker_seconds':float(sec),'ratio_to_A19':float(sec/ref)}
    physical=load(ROOT,'B15-physical-products.json')['by_histogram']
    primary=[r for r in load(ROOT,'B15-portfolio-ranks.json')['primary_euler_histograms'] if sum(r[:3])<10]
    primary+=load(ROOT,'B15-undifferentiated-ten.json')['visible_ten_field_euler_ranks']
    bare_only={};with_local={};primitive={};raw_primitive={}
    rp=load(ROOT,'B15-portfolio-ranks.json')['ordinary_primitive_histograms']
    for n in range(5,11):
        p_rows=[r for r in physical if sum(r[:3])==n]
        r_rows=[r for r in rp if sum(r[:3])==n]
        def minvert(rows):
            t,k,e=min(((r[3]+1)*prices[tuple(r[:3])],r[:3],r[3]) for r in rows)
            return dict(histogram=k,rank=e,readings=e+1,**pricestr(t))
        primitive[n]=minvert(p_rows);raw_primitive[n]=minvert(r_rows)
        cands=[];deriv=[]
        for h,c,f,x,y,e in primary:
            if h+c+f!=n or not f%2:continue
            rs=return_types(h,c,f)
            sec=sum(m*prices[t] for t,m in rs.items())
            charged=(e+1)*sec
            info=(h,c,f)
            cands.append((charged,info,e))
            # At n=10 no 11-field A19 tariff exists; omit the positive unknown cost.
            local=prices.get((h,c,f+1),Q(0))
            deriv.append((charged+(e+1)*local,info,e))
        def minin(rows):
            t,tag,e=min(rows);return dict(histogram=list(tag),rank=e,readings=e+1,**pricestr(t))
        bare_only[n]=minin(cands);with_local[n]=minin(deriv)
    fcount=206734012917;rcount=879921219878
    rr=[return_types(h,c,1) for h,c in [(0,8),(1,7),(2,6)]]
    live={}
    for key,fee in [('single_witness',[prices[0,9,0],prices[2,7,0],prices[2,7,0]]),
                    ('one_per_action_histogram',[sum(prices[t] for t in r) for r in rr]),
                    ('labelled_singletons',[sum(n*prices[t] for t,n in r.items()) for r in rr])]:
        total=fcount*fee[0]+rcount*min(fee[1:])
        live[key]=dict(per_rigid_row=[str(x) for x in fee],**pricestr(total))
    assert with_local[7]['histogram']==[6,0,1] and all(with_local[n]['worker_seconds']>=with_local[7]['worker_seconds'] for n in (8,9,10))
    return {'A19_forecast_exact_decimal':str(ref),'raw_primary_singleton_only_by_top_SUSY_grade':bare_only,
            'raw_primary_including_derivative_parameter_by_top_SUSY_grade':with_local,
            'primitive_unprojected_physical_generic':primitive,'primitive_unprojected_raw_generic':raw_primitive,
            'screened_rigid_nonzero_upper':live,'charged_lowest_raw_SUSY_words_with_multiplicities':{
              ','.join(map(str,k)):{'placements':v,'words_per_placement':word[k]} for k,v in
              return_types(6,0,1).items()},
            'compulsory_extra_pure_gauge_vertex':{'species':[6,0,2],'words':word[6,0,2]},
            'primitive_input_premise':'compatible lambda-one primitive; S3 for quantum use',
            'method':'sum the published word schedule per product and labelled placement; no shared tensors, interpolation, or analytic pruning charged here'}


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');a=p.parse_args()
    z=certificate();path=ROOT/'B15-prices.json'
    if a.verify:assert json.loads(path.read_bytes())==json.loads(json.dumps(z))
    else:path.write_bytes((json.dumps(z,indent=2,sort_keys=True)+'\n').encode())
    print('raw seven result',z['raw_primary_including_derivative_parameter_by_top_SUSY_grade'][7],flush=True)
    print('generic ten-only physical',z['primitive_unprojected_physical_generic'][10],flush=True)
