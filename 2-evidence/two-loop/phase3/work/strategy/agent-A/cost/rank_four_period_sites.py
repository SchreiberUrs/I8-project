"""Check the rank-four period envelope of one-direction horizontal jets and a physical five-point scalar block."""
from fractions import Fraction as Q
from itertools import combinations, permutations
from collections import Counter
from math import prod, fsum
from time import process_time
import json
from price_root_profiles import A, COST, ULTRA, read, check_stop
from reflected_lower_periods import B, matrix_rank


def bounds():
    intervals = {a["n"]: a["rows"] for a in read(ULTRA/"horizontal-label-intervals.json")["rows"]}
    odd = {a["n"]: a["nonzero"] for a in read(ULTRA/"three-plane-horizontal.json")["rows"]}
    covered = {a["n"]: {(tuple(nu),tuple(b)) for nu,b,*_ in a["rows"]}
               for a in read(ULTRA/"three-plane-jet-fibres.json")["rows"]}
    even = {a["n"]: a["rows"] for a in read(ULTRA/"even-three-plane-horizontal.json")["rows"]}
    geom = read(A/"A0021-price-pooled.json")["all_species_blind_geometries"]
    phase = read(A/"A0021-rank4-price.json")["paired_rank_four_phases"]
    prior = read(ULTRA/"common-ordinary-periods.json")
    book = read(B/"B19-sites.json")["sites"]
    stages = read(ULTRA/"parity-kernel-allocation-reflected.json")["all_stages"]
    rates = {(n,r,w,t): v for v,n,r,w,t,_ in stages}
    assert all(rates[n,3,w,t] <= v for (n,r,w,t),v in rates.items() if r == 4)
    common = read(COST/"reflected-lower-periods.json")
    threshold_checks = {}
    for memo in ("88","92"):
        portfolio = read(COST/("cycle6-closinghub-portfolio-"+memo+".json"))
        caps = {(w,r):v for w,r,_,v in portfolio["stage_prices"]}
        actual = dict(rates)
        for key,value in rates.items():
            n,r,w,t = key
            if n==9 and not t and r<=6:
                actual[key] = min(value,max(caps[w,k] for k in range(3,r+1)))
        assert all(actual[n,3,w,t]<=v for (n,r,w,t),v in actual.items() if r==4)
        partial = []
        for c in portfolio["cells"]:
            for branch,selected in enumerate(c["selected_partial_subsets"]):
                for r,w,deficit in selected:
                    if r==4:
                        full3=actual[9,3,w,0]
                        assert full3 <= c["tariff"]
                        partial.append(dict(branch=branch,weight=w,deficit=deficit,
                                            full_three_price=full3,paid_price=c["tariff"]))
        threshold_checks[memo]=dict(complete_pairs=sum(r==4 for n,r,w,t in actual),partial_four=partial)
    rows = []
    for n in range(5,10):
        lim = 12*(n-4)//(n-1)
        refined = {(tuple(nu),tuple(b)):hi for nu,b,lo,hi,_ in intervals[n]}
        if n % 2:
            entries = [(tuple(nu),tuple(b),v) for nu,b,v,*_ in odd[n] if sum(nu) <= lim]
        else:
            entries = [(tuple(nu),tuple(b),hi) for nu,b,_,hi,*_ in even[n]]
        hj = Counter()
        fallback = 0
        for nu,b,original in entries:
            if len(nu)>1:
                continue
            if n%2 and (nu,b) not in covered[n]:
                upper = original
                fallback += int(original>0)
            else:
                upper = min(original,refined.get((nu,b),0))
            hj[sum(nu)] = max(hj[sum(nu)],upper)
        m = [hj[i] for i in range(lim+1)]
        depths = [max(m[k:]) for k in range(1,len(m))]
        site = book[str(n)]
        extra = sum(site["nonzero_jet_schedule"][str(q)]["distinct_curves"] for q in (1,2))
        assert m[0] == next(x[2] for x in prior["rows"] if x[0]==n) and max(depths)<=m[0]
        rate = max(phase[str(k)]["common"] for k in range(4,max(4,n+n%2)+1,2))
        fee = sum(geom[str(n)]) * rate
        prev = site["zero_grade_sites"]
        pairs = sum(depths[::2])
        rows.append(dict(arity=n,m_j=m,base_sites=m[0],ordinary_offcentre=sum(depths),
                         reflected_setups=pairs,higher_rank_centers=extra,prior_sites=prev,
                         shared_sites=min(prev,pairs+extra),standalone_sites=min(prev,m[0]+pairs+extra),
                         cost_per_geometry_site=fee,unrefined_positive_fallbacks=fallback))
    old4 = fsum(r["prior_sites"]*r["cost_per_geometry_site"] for r in rows)
    assert abs(old4-common["new_per_rank"][1])<1
    out = {}
    for which in ("standalone_sites","shared_sites"):
        rank4 = fsum(r[which]*r["cost_per_geometry_site"] for r in rows)
        periods = fsum(common["new_per_rank"][i] for i in (0,2,3)) + rank4
        totals = {}
        for memo in ("88","92"):
            d = read(COST/("morning-combined-"+memo+".json"))
            totals[memo] = {}
            for label in ("small","alternative","smallest_support"):
                total = fsum((d["lower_graphs"],d[label]["upper"],periods))
                totals[memo][label] = dict(total=total,percent_from_original=100*(1-total/d["original"]))
        out[which] = dict(rank_four_periods=rank4,periods=periods,rank_four_factor=old4/rank4,
                          totals=totals)
    return dict(rows=rows,complete_legacy_threshold_pairs=sum(r==4 for n,r,w,t in rates),actual_thresholds=threshold_checks,branches=out)


def scalars(p):
    gram = [[x[0]*y[1]+x[1]*y[0]-2*(x[2]*y[2]+x[3]*y[3]) for y in p] for x in p]
    assert all(gram[i][i]==0 for i in range(5)) and not any(map(sum,zip(*p)))
    g = [gram[i][j] for i,j in combinations(range(5),2)]
    assert all(g)
    power = {j:sum(z**j for z in g) for j in (2,3,4,6)}
    cycles = sum((gram[i][j]*gram[j][k]*gram[k][i])**2 for i,j,k in combinations(range(5),3))
    star = sum(sum(z*z for z in row)**3 for row in gram)
    def minor(ids):
        return sum((-1)**sum(x[i]>x[j] for i,j in combinations(range(4),2))
                   *prod(gram[ids[i]][ids[x[i]]] for i in range(4)) for x in permutations(range(4)))
    witness = power[2] * sum(minor(ids) for ids in combinations(range(5),4))
    return [power[6],power[3]**2,power[4]*power[2],power[2]**3,cycles,star,witness]


def fixture():
    # Signed Veronese momenta with barycentric weights annihilating the first three powers.
    xsets = ((0,1,2,3,5),(0,1,3,5,11),(0,2,3,8,13),(1,3,5,9,16),(0,1,4,9,17),(0,2,7,11,19))
    base = []
    for i,x in enumerate(xsets):
        alpha = [Q((i+1)*z+5,prod(z-u for u in x if u!=z)) for z in x]
        points = [(a,a*z*z,a*z,Q(0)) for a,z in zip(alpha,x)]
        values = scalars(points)
        assert not values[-1] and matrix_rank(points)==3
        if matrix_rank(base+[values])>len(base):
            base.append(values)
        if len(base)==4:
            break
    assert len(base)==4
    u = [a*z for a,z in zip(alpha,x)]
    v = (1,-2,3,1,-3)
    w = (1,-1,0,0,0)
    aa = sum(z*y for z,y in zip(x,w))
    bb = sum(y*y/a for y,a in zip(w,alpha))
    cc = sum(y*y/a for y,a in zip(v,alpha))
    assert aa and cc
    pair = []
    for s in (Q(1,17),Q(-1,17)):
        t = -2*aa*s/(cc+bb*s*s)
        y = [z+s*t*h for z,h in zip(u,w)]
        pp = [(a,(z*z+(t*h)**2)/a,z,t*h) for a,z,h in zip(alpha,y,v)]
        assert matrix_rank(pp)==4
        pair.append(scalars(pp))
    assert pair[0] == pair[1] and pair[0][-1] and matrix_rank(base+[pair[0]])==5
    return dict(rank_three_sites=4,rank_three_row_rank=4,rank_four_additional_geometry=1,
                rank_after=5,rank_four_gram_witness=str(pair[0][-1]),
                all_ordinary_sites_conserving_and_regular=True,opposite_parameters_match=True)


def main():
    check_stop()
    st=process_time()
    z=bounds()
    z["scalar_five_point_control"]=fixture()
    z["cpu_s"]=process_time()-st
    check_stop()
    (COST/"rank-four-period-sites.json").write_text(json.dumps(z,indent=2)+"\n",encoding="ascii")
    print([(r["arity"],r["shared_sites"],r["standalone_sites"]) for r in z["rows"]])
    print(z["branches"],z["scalar_five_point_control"],"CPU",z["cpu_s"])


if __name__ == "__main__":
    main()
