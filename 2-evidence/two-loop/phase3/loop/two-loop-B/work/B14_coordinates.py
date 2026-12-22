"""Exact coefficient-probe and action-coordinate counts in the ten-dimensional ordinary BV chart."""
from collections import defaultdict
from math import comb
from itertools import product


def letters(with_lorentz):
    # Entries are multiplicity, ghost number, twice (engineering dimension plus ghost), parity.
    # A charged form in 11D already includes B2 on restriction. The internal diffeo supplies RR1 gauge.
    data = [
        (66, 0, 0, 0), (165, 0, 0, 0), (352, 0, 1, 1),
        (11, 1, 0, 1), (32, 1, 1, 0), (55, 1, 0, 1),
        (11, 2, 0, 0), (1, 3, 0, 1)]
    if with_lorentz:
        data.extend([(55, 0, 0, 0), (55, 1, 2, 1)])
    return data + [(n, -1-g, 2-w, 1-e) for n,g,w,e in data]


def coordinate_counts(maxn=15, cap=42, tangent=10, with_lorentz=False):
    """Newton's exact super-symmetric-power recurrence. All arithmetic uses ordinary integers."""
    data = letters(with_lorentz)
    for n,g,w,e in data:
        assert (w+g)%2 == e
    powers = []
    for k in range(1,maxn+1):
        ch = defaultdict(int)
        for n,g,w,e in data:
            sign = -1 if e and (k%2 == 0) else 1
            for j in range((cap//k-w)//2+1):
                ch[k*g,k*(w+2*j)] += n*sign*comb(tangent+j-1,j)
        powers.append({key:v for key,v in ch.items() if v})
    hs = [{(0,0):1}]
    out = [{}]
    for m in range(1,maxn+1):
        stage = defaultdict(int)
        for k in range(1,m+1):
            for (g,w),v in powers[k-1].items():
                for (gp,wp),vv in hs[m-k].items():
                    if w+wp<=cap:
                        stage[g+gp,w+wp] += v*vv
        assert all(v%m==0 for v in stage.values())
        h = {a:v//m for a,v in stage.items() if v}
        assert min(h.values())>=0
        hs.append(h)
        # Each m>=1 has ten independent linear equations for total momentum.
        # Exactness survives the finite labelled-permutation average, including Koszul signs.
        out.append({(g,w):sum((-1)**j*comb(tangent,j)*h.get((g,w-2*j),0)
                                for j in range(min(tangent,w//2)+1)) for g,w in h})
        assert min(out[-1].values())>=0
    return out


def independent_two_leg_check(data, r, w, tangent=10):
    # Total momentum sets p2=-p1. Exchange of two identical letters negates a degree-k momentum.
    ans=0
    for i,(n,g,u,e) in enumerate(data):
        for j in range(i,len(data)):
            nn,gg,v,ee=data[j]
            k,odd=divmod(w-u-v,2)
            if g+gg!=r or k<0 or odd:
                continue
            if i==j:
                mult=(n*n+((-1)**(e+k))*n)//2
            else:
                mult=n*nn
            ans+=mult*comb(tangent-1+k,k)
    return ans


def certificate():
    totals={}
    for frame in (False,True):
        h=coordinate_counts(with_lorentz=frame)
        for g in range(-4,5):
            for w in range(43):
                assert h[2].get((g,w),0)==independent_two_leg_check(letters(frame),g,w)
        by_m=[]
        for m in range(2,16):
            by_m.append({
                "valence":m,"anomaly_ghost1_density20":h[m].get((1,42),0),
                "counterterm_ghost0_density20":h[m].get((0,40),0),
                "insertion_ghost0_density12":h[m].get((0,24),0),
                "insertion_closure_ghost1_density12":h[m].get((1,26),0)})
        totals['coframe' if frame else 'symmetric_metric']={
            "by_valence":by_m,
            "all_lower_anomaly_coordinates_through_10_from_2":sum(row["anomaly_ghost1_density20"] for row in by_m[:9]),
            "all_anomaly_coordinates_through_11_from_2":sum(row["anomaly_ghost1_density20"] for row in by_m[:10]),
            "all_anomaly_coordinates_through_12_from_2":sum(row["anomaly_ghost1_density20"] for row in by_m[:11]),
            "all_weight18_boundaries_generator_coordinates_through_11_from_2":sum(row["counterterm_ghost0_density20"] for row in by_m[:10]),
            "weight10_insertion_coordinates_through_14_from_4":sum(row["insertion_ghost0_density12"] for row in by_m[2:13]),
            "raw_insertion_closure_coordinates_through_15_from_4":sum(row["insertion_closure_ghost1_density12"] for row in by_m[2:14])}
        # Closed binary parents: allow threes and freeze the free two-point data. Each partner
        # has valence at least three; a through-11 bracket therefore uses each parent through 10.
        totals['coframe' if frame else 'symmetric_metric']["binary_parent_coordinate_bounds"]={
            str(w):sum(h[m].get((0,2*(w+2)),0) for m in range(3,11)) for w in range(2,18,2)}
    return totals


if __name__=='__main__':
    import json
    print(json.dumps(certificate(),indent=2))

