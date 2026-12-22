"""Price raw pole tomography in low or top-feeding histograms and stationary
pole tomography on the remaining upper-irrelevant Euler ideal, through arity 9.
The pivot-free geometry and depth margins are recorded independently of timings.
"""
from collections import Counter
from functools import cache
from itertools import product
from pathlib import Path
from math import comb
from time import perf_counter
import json
from A0012_generic_tree_inventory import S,currents,full,partitions_by_type
from A0013_angular_transfer import controls

ROOT=Path(__file__).resolve().parent
def load(s):return json.loads((ROOT/(s+'.json')).read_bytes())
def name(x):return ','.join(map(str,x))
def safe(x):
    h,c,s=x
    return s>=2 or sum(x)+h>11

@cache
def census(x,cap,k):
    placements=Counter()
    for parts,m in partitions_by_type(x,cap).items():
        if len(parts)<k:continue
        for y in product(*(currents(a)[0] for a in parts)):
            hist=tuple(y.count(i) for i in S)
            if safe(hist):placements[hist]+=m
    return placements

def excluded_margin(n):
    # Remove tuples with a zero leg or dependent momentum columns, or whose
    # span has fewer than two nondegenerate orthogonal normal directions.
    b=n-1;rankrows=[];zerorows=[]
    for m in range(1,b+1):
        for r in range(min(m,11-m)+1):
            if m==b and m+r<=9:continue
            base=(11-m)*(b-m)+r*(r+1)//2
            # Null constraints in a rank-(m-r) quadratic space on conserved
            # columns: at most one constraint can fail after choosing b of them
            # independently at general positions, except when the form vanishes.
            lost=n if m==r else 1 if m-r<=2 else 0
            rankrows.append([m,r,base,lost,base-lost])
    for z in range(1,n-1):
        deficit=1 if n-z==2 else 0
        zerorows.append([z,11*z-deficit-7*z])
    zerorows.append([n,11*b-7*n])
    assert min(row[-1] for row in rankrows+zerorows)>=2
    return dict(rank_drop_or_bad_radical=rankrows,zero_legs=zerorows)

def plane_injectivity(n):
    # It suffices that a plane symbol has no section supported on rank drop
    # or zero legs. Its full-rank span always lies in the nondegenerate H9.
    b=n-1;rows=[]
    for m in range(1,b):
        for r in range(min(m,9-m)+1):
            loss=n if m==r else 1 if m-r<=2 else 0
            rows.append((9-m)*(b-m)+r*(r+1)//2-loss)
    rows += [2*z-int(n-z==2) for z in range(1,n-1)]
    rows.append(9*b-7*n)
    assert min(rows)>=1
    return min(rows)

def main():
    controls();start=perf_counter()
    ad,pl,tw=[load('A0013-pole-dimensions_st-'+v)['rows'] for v in ('ambient','plane','twist')]
    p0=load('A0013-pole-price');clock=load('A0012-price');grp=load('A0012-grouped-price')
    hist=p0['histogram']; stationary={};rates={}
    for x,y,z in zip(ad,pl,tw):
        h,c,s=x[:3];n=h+c+s;key=name((h,c,s))
        assert x[:3]==y[:3]==z[:3]
        if n>=5:
            assert (y[4]+z[4])%2==0
            v=(y[4]+z[4])//2-x[4];assert 0<=v<=hist[key]['priced_rank']
            stationary[h,c,s]=v
        even=str(max(4,n+n%2))
        rates[h,c,s]=tuple(clock['rates_by_even_bin'][even]+[grp['grouped_rate'][even]])
    routes={}
    for k in range(5,11):
        controls();roots=0;values=0;reads=Counter();data={};per_hist={};ng=Counter()
        for row in ad:
            x=tuple(row[:3]);n=sum(x);key=name(x)
            use=n>=k and safe(x);v=stationary[x] if use else hist[key]['priced_rank']
            values+=v;ng[n]+=v
            if use:
                cap=n-k+1
                for y,m in census(x,cap,k).items():reads[y]+=m*v
                amount=sum(m for s,m in full(x,cap).items() if s!='local placements' and not s.startswith('inverse'))
                roots+=v*amount
            else:reads[x]+=v
            per_hist[key]=[int(use),v]
        sec=[0.]*3;words=[0]*3
        for x,m in reads.items():
            for j,(v,r) in enumerate(zip(hist[name(x)]['per_read_word_counts'],rates[x])):
                words[j]+=m*v;sec[j]+=m*v*r
        routes[k]=dict(first_stationary_arity=k,probe_ceiling=values,bins=dict(ng),ordinary_placements=sum(reads.values()),
            words=words,seconds_by_channel=sec,quantum_seconds=sum(sec),tree_root_ops=roots,
            tree_seconds=roots*clock['measured_tree_seconds_per_update'],hist=per_hist)
        if k==10:
            assert values==p0['pole_dense_quantum_rows'][1]
            assert abs(sum(sec)/p0['word_seconds']-1)<1e-12
    out=dict(routes=routes,
        excluded_depth={n:excluded_margin(n) for n in range(5,10)},
        plane_complement_min_depth={n:plane_injectivity(n) for n in range(5,10)},
        conserved_stationary_char_checks={n:[9*(n-1)-7*n,9*(n-1)-(8+7*(n-1))] for n in range(5,10)},
        margin_11d_next_form_gauge_cokernel={n:11*(n-1)-(9+7*(n-1)) for n in range(5,10)},
        n9_reduction={name(x):[hist[name(x)]['priced_rank'],v] for x,v in stationary.items() if sum(x)==9 and safe(x)},
        proof_scope='safe means at least two spinors, or bosonic valence plus metric count greater than eleven. Raw lower orders are removed by ambient lifts. Cap n-k+1 suffices for Euler terms whose coefficient has at least k-1 fields. Select pole probes by first nonzero homogeneous symbol, with later quantum arities restricted to at least k in this stream. Costs use labelled tree placements and fixed A12 word rates.',
        seconds=perf_counter()-start)
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
