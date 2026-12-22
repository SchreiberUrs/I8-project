"""Replay the certified Memo 68 menus; change only prices of uniformly checked profiles.

The published certificate sets and their full-rank tests are retained. Candidate
new prices replace the individual nine-leg tariffs before taking each minimax.
"""
from collections import defaultdict
from functools import cache
from itertools import combinations_with_replacement
from pathlib import Path
import json,sys,time
from price_root_profiles import COST,ULTRA,check_stop,price,read

DB=COST/"root-profile-rates.jsonl"

class Menu:
    def __init__(self):
        data=read(ULTRA/"simplex-global-profile-price-02468.json")["rows"]
        self.original=[r[3] for r in data]
        self.word=["".join(s*n for s,n in zip("HCS",map(int,r[1].split(",")))) for r in data]
        self.q=[r[2] for r in data]
        keys={tuple(sorted(zip(word,q))):i for i,(word,q) in enumerate(zip(self.word,self.q))}
        self.types=sorted({t for k in keys for t in k})
        im=read(ULTRA/"ward-triplet-image-65521.json")
        hard=defaultdict(list)
        for pro,m,tags in im["rows"]:
            for t in tags:hard[m,t].append(tuple(map(tuple,pro)))
        self.constraints=defaultdict(list)
        for soft in combinations_with_replacement(self.types,6):
            h=tuple(sorted(4-z for s,z in soft))
            for w in (2,4,6,8,10):
                m=4+2*w+sum(z for s,z in soft)
                if not 0<=m<=8:continue
                for effective,t in hard:
                    if effective==m:
                        ids=tuple(keys[tuple(sorted(soft+p))] for p in hard[m,t])
                        self.constraints[w,h+(m,)].append(ids)
        self.anchor={}
        for w,r,h,c,*_ in read(ULTRA/"simplex-adaptive-anchor-price-0246.json")["rows"]:
            k=w,r,tuple(h)
            self.anchor[k]=min(c,self.anchor.get(k,c))
        self.baseline=read(ULTRA/"simplex-physical-triplet-allocation.json")
        self.old_split={(w,r,tuple(h)+(m,)):v for w,r,h,m,v,*_ in read(ULTRA/"simplex-triplet-image-price.json")["rows"]}
        self.family={}
        for w,rank,tag,c,hh in self.baseline["per_family_prices"]:
            k=w,rank
            if k not in self.family or c<self.family[k][0]:self.family[k]=(c,tag)
        self.histograms={}
        for (w,r),(amount,tag) in self.family.items():
            if tag in self.histograms:continue
            cert=read(ULTRA/(tag+".json"))
            assert all(v["total_rank"]==v["dimension"] for v in cert["results"].values())
            if "spatial_six_and_seventh" in cert:
                self.histograms[tag]=[tuple(row[0]) for row in cert["spatial_six_and_seventh"]]
            else:
                hs=set()
                for row in cert["histograms"]:
                    h=row[0]
                    for m in set(h):
                        b=list(h);b.remove(m);hs.add(tuple(b)+(m,))
                self.histograms[tag]=sorted(hs)

    def evaluate(self,w,r,vals,check=False):
        old,tag=self.family[w,r]
        rows=[]
        for h in self.histograms[tag]:
            req=self.constraints[w,h]
            maxima=[min((vals[i][r-3],i) for i in ids) for ids in req]
            cost=max(a for a,i in maxima)
            if check: assert abs(cost-self.old_split[w,r,h])<1.e-4
            cap=self.anchor[w,r,tuple(sorted(h))]
            rows.append((min(cap,cost),h,cap,cost,req,maxima))
        new=max(a[0] for a in rows)
        if check: assert abs(new-old)<1.e-4,(w,r,new,old)
        return new,rows

    def history(self):
        vals=[z.copy() for z in self.original];known=set()
        if DB.exists():
            for line in DB.read_text("ascii").splitlines():
                row=json.loads(line);i=row["id"]
                assert self.word[i]==row["word"] and self.q[i]==row["q"]
                vals[i]=row["selected"];known.add(i)
        return vals,known

    def shortlist(self,w,r,vals,known,ratio):
        cap,rows=self.evaluate(w,r,vals)
        candidates={}
        for bound,h,anchor,trip,req,fees in sorted(rows,reverse=True):
            if bound<ratio*cap:break
            for ids,(cost,chosen) in zip(req,fees):
                if cost<ratio*cap:continue
                if chosen not in known and self.word[chosen].count("S")<=4:
                    candidates[chosen]=max(cost,candidates.get(chosen,0))
        return sorted(candidates,key=lambda i:-candidates[i])

def run():
    menu=Menu()
    vals,known=menu.history()
    for (w,r),data in menu.family.items():menu.evaluate(w,r,menu.original,True)
    print("Reproduced all",len(menu.family),"historic winning menu maxima.",flush=True)
    cmd=sys.argv[1]
    if cmd=="price":
        w,r,maxjobs=int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4])
        ratio=float(sys.argv[5]) if len(sys.argv)>5 else 0.97
        timecap=float(sys.argv[6]) if len(sys.argv)>6 else 120.
        start=time.monotonic()
        for _ in range(maxjobs):
            ids=menu.shortlist(w,r,vals,known,ratio)
            if not ids or time.monotonic()-start>timecap:break
            i=ids[0]
            check_stop()
            out=price(menu.word[i],tuple(menu.q[i]))
            row=dict(id=i,word=menu.word[i],q=menu.q[i],selected=[z["selected"] for z in out["summary"]],
                     separate=[z["all_partition_separate"] for z in out["summary"]],
                     signatures=out["signatures"],placements=out["placements"],elapsed_s=out["elapsed_s"])
            with DB.open("a",encoding="ascii") as f:f.write(json.dumps(row,separators=(",",":"))+"\n")
            vals[i]=row["selected"];known.add(i)
            print("profile",i,menu.word[i],menu.q[i],round(out["elapsed_s"],2),flush=True)
        report(menu,vals)
    elif cmd=="report":report(menu,vals)
    else:raise ValueError(cmd)

def report(menu,vals):
    caps={(w,r):menu.evaluate(w,r,vals)[0] for w,r in menu.family}
    for base in ("rank-six-complete-allocation","five-plane-chiral-allocation"):
        data=read(ULTRA/(base+".json"));prev=0.;cost=0.;changes=[]
        for c in data["cells"]:
            offers=[]
            for n,r,w,t in c["events"]:
                if n==9 and not t:
                    candidate=max(caps.get((w,j),float("inf")) for j in range(3,r+1))
                else:candidate=float("inf")
                offers.append(min(c["tariff"],candidate))
            cap=max(prev,max(offers));prev=cap
            cost+=c["spent"]*cap
            if cap<c["tariff"]-0.001:changes.append([c["events"],c["spent"],c["tariff"],cap])
        original=sum(c["spent"]*c["tariff"] for c in data["cells"])
        assert abs(data["lower"]-original)<5.
        print(base,"new total",round(cost+data["upper"]+data["periods"]),"savings",round(original-cost),"cells",changes,flush=True)

if __name__=="__main__":
    run()
