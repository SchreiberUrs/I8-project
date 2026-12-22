"""Plan verified uniform repricings across the frozen Memo 68 test families.

Known matrix ranks and the list of candidate pure polarizations stay fixed.
For a given tariff target we test which hard-triplet or fixed-pair choices can
meet it; only an actually counted alternative enters a published upper price.
"""
from collections import defaultdict,Counter
from pathlib import Path
import json,sys,time
from reprice_menus import Menu,report,DB
from price_root_profiles import COST,ULTRA,check_stop,price,read,phase_data

def grouped_key(s):
    return tuple(sorted(s))

class BothMenus(Menu):
    def __init__(self):
        super().__init__()
        data=read(ULTRA/"simplex-global-profile-price-02468.json")["rows"]
        self.anchor_sets=defaultdict(lambda:defaultdict(list))
        self.floor=[]
        self.compiled=[]
        units,pp,group=phase_data()
        for i,(w,k,q,r,b,c) in enumerate(data):
            v=units[k]
            bare=[min(v["seconds"],v["orbits"][0]*p["10"]["physical"]+v["orbits"][1]*p["10"]["FP"]+v["orbits"][2]*group["10"],
                      b[0]*p["10"]["physical"]+b[1]*p["10"]["FP"]+b[2]*group["10"]) for p in pp]
            comp=[c[0]*p["10"]["physical"]+c[1]*p["10"]["FP"]+c[2]*group["10"] for p in pp]
            self.floor.append([min(o,cp,bp) for o,cp,bp in zip(r,comp,bare)])
            self.compiled.append(comp)
            for spec,charge in (("H",4),("H",0),("C",2),("C",0),("S",3),("S",1)):
                own=[x for t,x in zip(self.word[i],q) if t==spec]
                if charge not in own:continue
                own.remove(charge)
                if -charge not in own:continue
                h=list(q);h.remove(charge);h.remove(-charge)
                degrees=grouped_key(4-z for z in h)
                self.anchor_sets[w,degrees][spec+str(charge)].append(i)

    def cap_components(self,w,r,vals,h):
        req=self.constraints[w,h]
        tr=max(min(vals[i][r-3] for i in ids) for ids in req)
        anchors=self.anchor_sets[w,grouped_key(h)]
        ac=min(max(vals[i][r-3] for i in ids) for ids in anchors.values())
        return tr,ac

    def evaluate(self,w,r,vals,check=False):
        old,tag=self.family[w,r]
        rows=[]
        for h in self.histograms[tag]:
            tr,ac=self.cap_components(w,r,vals,h)
            if check:
                assert abs(tr-self.old_split[w,r,h])<1.e-4
                assert abs(ac-self.anchor[w,r,grouped_key(h)])<1.e-4,(w,r,h,ac)
            rows.append((min(tr,ac),h))
        got=max(a[0] for a in rows)
        if check:assert abs(got-old)<1.e-4
        return got,rows

    def conservative(self,vals,known):
        # Avoid a dormant assumption about spectator weights on high-fermion
        # profiles. Their compiled count uses the one physical axis alone.
        safe=[r.copy() for r in vals]
        for i,ws in enumerate(safe):
            if self.word[i].count("S")>4:safe[i]=self.compiled[i].copy()
        return safe

    def plan(self,w,r,tgt,vals,known):
        j=r-3
        def eligible(i):
            return self.word[i].count("S")<=4 and i not in known and self.floor[i][j]<=tgt
        alljobs=Counter()
        for h in self.histograms[self.family[w,r][1]]:
            tr,ac=self.cap_components(w,r,vals,h)
            if min(tr,ac)<=tgt:continue
            options=[]
            if tr>tgt:
                jobs=set()
                for ids in self.constraints[w,h]:
                    if any(vals[i][j]<=tgt for i in ids):continue
                    group=[i for i in ids if eligible(i)]
                    if not group:break
                    jobs.add(min(group,key=lambda i:(.7*vals[i][j]+.3*self.floor[i][j],i)))
                else:options.append(jobs)
            for ids in self.anchor_sets[w,grouped_key(h)].values():
                need={i for i in ids if vals[i][j]>tgt}
                if all(eligible(i) for i in need):options.append(need)
            if not options:return None
            jobs=min(options,key=lambda q:(len(q),sum(vals[i][j] for i in q)))
            alljobs.update(jobs)
        return alljobs

def main():
    m=BothMenus();vals,known=m.history();vals=m.conservative(vals,known)
    for w,r in m.family:m.evaluate(w,r,m.original,True)
    if sys.argv[1]=="report":
        report(m,vals)
        return
    w,r,n=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
    duration=float(sys.argv[4]) if len(sys.argv)>4 else 115
    start=time.monotonic()
    for it in range(n):
        if time.monotonic()-start>=duration:break
        check_stop();cap,_=m.evaluate(w,r,vals)
        for frac in (.03,.02,.01,.005,.002,.0005,.0001,.00001,.000001):
            jobs=m.plan(w,r,(1-frac)*cap,vals,known)
            if jobs:break
        else:
            print("No cheaper target at current precision with these alternatives",flush=True)
            break
        i=max(jobs,key=lambda a:(jobs[a],-vals[a][r-3]))
        out=price(m.word[i],tuple(m.q[i]))
        row=dict(id=i,word=m.word[i],q=m.q[i],selected=[z["selected"] for z in out["summary"]],
                 separate=[z["all_partition_separate"] for z in out["summary"]],
                 signatures=out["signatures"],placements=out["placements"],elapsed_s=out["elapsed_s"])
        with DB.open("a",encoding="ascii") as f:f.write(json.dumps(row,separators=(",",":"))+"\n")
        vals[i]=row["selected"];known.add(i)
        print("profile",i,"stage",w,r,"before",round(cap),"target",frac,"s",round(out["elapsed_s"],3),flush=True)
    report(m,vals)
if __name__=="__main__":main()
