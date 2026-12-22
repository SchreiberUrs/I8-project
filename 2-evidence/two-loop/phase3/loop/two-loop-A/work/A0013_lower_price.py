"""Reprice A12's direct implementation on the form-Ward-screened design.
A reference evaluation charges every surviving product before the unknown
target-specific adjoint zeros. Timing transfers are forecasts.
"""
from collections import Counter
from pathlib import Path
import json
from A0012_direct_probe_counts import read,encode,S,full
from A0012_price import primary_work
from A0012_ordinary_species import inverse,unpack
from A0013_angular_transfer import controls

ROOT=Path(__file__).resolve().parent
def load(name):return json.loads((ROOT/(name+'.json')).read_bytes())

def main():
    controls()
    ward=load('A0013-form-ward-counts')
    old=load('A0012-price')
    rows=[r for r in ward['rows'] if r[-2]!='action']+[r for r in load('A0012-lower-chart-dimensions')['rows'] if r[0]==9]
    assert sum(r[-1] for r in rows)==ward['surviving_design']
    probes=Counter();trees=Counter();changes=0
    for n,h,c,s,g,m in rows:
        if not m:continue
        z=(h,c,s);cap=7 if n==9 else n
        for k,v in read(z,cap,g,n==9).items():probes[k]+=v*m
        for k,v in full(z,cap).items():trees[k]+=m*v
        changes+=m*primary_work(z,cap,g,n==9)
    census=load('A0012-ordinary-species')['census']
    bare=unpack(inverse('HCS','P')[1][1])
    grouped=load('A0012-grouped-price')
    bins=Counter();sectors={};count=[0]*3;time=[0.]*3
    for (h,c,s),m in probes.items():
        n=h+c+s;even=max(4,n+(n%2))
        rates=old['rates_by_even_bin'][str(even)]+[grouped['grouped_rate'][str(even)]]
        for e,p,f in census.get(f'{h},{c},{s}',[]):
            fixed=bare.get((h,c,s,e),0) if e>3 else 0
            vals=[m*(p-12*fixed),6*m*(f-fixed),3*m*fixed]
            assert min(vals)>=0
            key=f'{n},{e}';row=sectors.setdefault(key,[0]*3)
            for j,w in enumerate(vals):row[j]+=w;count[j]+=w;time[j]+=w*rates[j]
        bins[n]+=m
    a=ward['partial_action_by_n'];phys=load('A0012-physical-spin11')['physical_Ward_action_by_valence']
    # Rank of a block triangular minor, from the free physical action dimensions.
    physical={n:phys[n] for n in range(4,10)}
    lower=sum(a[str(n)]-physical[n] for n in physical)
    upper=11+737+1+sum(a[str(n)] for n in physical)
    assert (lower,upper)==(611543860075747722,612163396093896615)
    rootops=sum(v for k,v in trees.items() if not str(k).startswith('inverse') and k!='local placements')
    troot=old['measured_tree_seconds_per_update']
    fp=load('A0013-fp-prune')['results'];upper_price=0;top={}
    for key,w in grouped['screened_top'].items():
        pp,ff=w['retained'];pr,fr=w['seconds']
        assert ff==fp[key]['before']
        new=fp[key]['raw']['total'];t=pr+fr*new/ff
        top[key]=dict(physical=pp,FP=new,worker_seconds=t);upper_price+=t
    rate=old['fixed_prime_seconds_per_cubic_unit'];qr=old['exact_rational_seconds_per_cubic_unit']
    obs=ward['surviving_design'];ss=sum(r[-1]**2 for r in rows);cc=sum(r[-1]**3 for r in rows)
    # Hypothetical precomputed D0 nullbasis and invariant bases; no claim that
    # obtaining them for free is possible. Tall dense column reduction remains.
    cubic=obs*upper**2+cc
    eval_seconds=old['basis_evaluation_seconds']
    residual_assembly=obs*upper*eval_seconds
    totals={'lower_rows':obs,'root_ops':rootops,'primary_ops':changes,
        'classical_tree_seconds':troot*rootops,'primary_seconds':changes*troot,
        'ordinary_placements':sum(probes.values()),'lower_words':count,'quantum_worker_seconds_by_channel':time,
        'quantum_worker_seconds':sum(time),'quantum_ideal_1000_seconds':sum(time)/1000,
        'old_quantum_seconds':sum(grouped['inventory']['direct']['seconds']),
        'retained_upper_price':upper_price,'upper_words':top,'rank_interval':[lower,upper],
        'min_eight_byte_square_bytes':8*lower**2,'all_live_rectangular_bytes':obs*upper*8,
        'optimistic_assumptions_for_dense':'D0 kernel and common evaluation bases already given; shared lower products charged once per residual matrix entry',
        'one_large_invariant_eval_seconds':eval_seconds,'residual_assembly_proxy_seconds':residual_assembly,
        'one_prime_dense_cubic_seconds':cubic*rate,'exact_dense_cubic_proxy_seconds':cubic*qr,
        'dense_square_certificate_entries':ss,'dense_cubes_in_design_selection':cc,
        'one_prime_square_solve_at_rank_lower_end_seconds':lower**3*rate}
    print(json.dumps(dict(**totals,ordinary_placements_by_arity=dict(bins),placements_by_histogram=encode(probes),
        words_by_arity_and_edges=sectors,method='next higher measured even-valence A12 single-word rates, complete bare C bubble grouped at measured rate; generic full-design replay after exact abelian form zeros, before further target sparsity. Upper incorporates the signed neutral FP sieve.'),indent=2))
if __name__=='__main__':main()
