import json, sys
tot = {}; ws = 0.0; nodes = None
for fn in sys.argv[1:]:
    d = json.load(open(fn)); ws += d["weight_sum"]; nodes = d["nodes"]
    for mu, v in d["results"].items():
        t = tot.setdefault(mu, [0.0]*4)
        t[0] += v["Delta"][0]; t[1] += v["term_lam<phi>"]; t[2] += v["term_<lam' phi>"]; t[3] += v["term_mu<Theta lam'.r' phi>"]
print(json.dumps({"nodes": nodes, "weight_sum": ws, "Delta,t1,t2,t3": {mu: [round(x, 6) for x in t] for mu, t in tot.items()}}))
