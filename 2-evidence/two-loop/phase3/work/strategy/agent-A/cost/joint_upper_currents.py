"""Price both charged current slots jointly on the five-to-three upper, retaining the original word bins.

The exact neutral wave train is flat. With one distinguished charged perturbation
a classical vertex can accept either one neutral form or two neutral forms.
The latter requires both the incoming and outgoing charged states to be metrics.
All one-neutral zeros use full physical stress/CS sources before inverse propagation.
"""
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement
import argparse,json,sys,time
from price_root_profiles import A,COST,ULTRA,check_stop,read
sys.path[:0]=[str(ULTRA),str(A)]
from five_three_pencil_price import pencil,table,choices,collapse,plus
from five_three_merger_species import hc,pad,stress,cs,wedge,Q,upper_pull,scale,RHO
from clebsch_colored_words import word_count

H,C=1,2

def singleton_maps(centers,pairs):
    f={}
    k0=tuple(pad(tuple(hc.geom()[leg])) for leg in (8,9))
    for j,G in enumerate(pairs):
        for axis,pair in enumerate(G):
            for leg,raw in enumerate(pair):
                form={int(m):Q(x) for m,x in raw.items()}
                f[j,axis,leg]=wedge(k0[leg],upper_pull(form,scale(-1,RHO[j])))
    maps={}
    for ic,c in enumerate(centers):
        base={}
        for ix,row in enumerate(c["centered_frequencies"]):
            h=pad(tuple(map(Q,row)))
            for b,rep in enumerate(((-4,0,2,3),(Q(1,21),0,0,0))):
                base[2*ix+b]=wedge(h,hc.form(h[:5],rep+(0,)))
        for k,F in f.items():
            ans={i:(int(bool(stress(F,N))) | (2*bool(cs(F,N)))) for i,N in base.items()}
            maps[ic,*k]=ans
    return maps

def tariffs():
    raw=read(ULTRA/"clebsch-colored-word-index.json")
    indices={tuple(map(int,k.split(","))):[{tuple(map(int,s.split(","))):c for s,c in d.items()} for d in a] for k,a in raw["indices"].items()}
    pooled=read(A/"A0021-price-pooled.json")["phases"]
    previous=read(A/"A0012-price.json")["rates_by_even_bin"]
    grouped=read(A/"A0012-grouped-price.json")["grouped_rate"]
    detail=read(A/"A0021-ranktwo-flow.json")["raw_upper_detail"]
    by={}
    for k,r in detail.items():
        h,a,b,sg,wk=k.split(",")
        if h=="0":by.setdefault((int(a),int(b)),[]).append((sg,wk,[row[0] for row in r["bins"]]))
    @cache
    def cost(a,b,mult):
        n=sum(mult);e=n+2;t=str(max(4,e+e%2));res=[]
        for sg,wk,bins in by[a,b]:
            val=0.;elidable=0.;cc=int(sg=="H")+int(wk=="H")
            for E in bins:
                p,f,g,geo=[word_count(q,mult) for q in indices[n,cc,e+3-E]]
                old=p*previous[t][0]+f*previous[t][1]+g*grouped[t]
                new=p*pooled[t]["physical"]+f*pooled[t]["FP"]+g*grouped[t]+min(p+f,geo)*pooled[t]["common"]/2
                common=min(p+f,geo)*pooled[t]["common"]/2
                val+=min(old,new)
                elidable+=max(0.,min(old,new)-common)
            res.append((H if sg=="H" else C,H if wk=="H" else C,val,elidable))
        return res
    return cost

def parent_map(tags):
    @cache
    def possible(labels):
        if not labels:return C
        if len(labels)==1:return tags[labels[0]]
        result=0
        for i,v in enumerate(labels):
            prior=possible(labels[:i]+labels[i+1:])
            # HC can exchange on one neutral; CC also has a CS transition.
            if prior&C:result|=H|C
            if prior&H:result|=C
            for j in range(i+1,len(labels)):
                rem=labels[:i]+labels[i+1:j]+labels[j+1:]
                if possible(rem)&H:result|=H
            if result==H|C:break
        return result
    return possible

def main():
    st=time.perf_counter();tic=time.process_time()
    centers=read(ULTRA/"rank-three-axis-centers.json")["centers"]
    rule=read(ULTRA/"five-three-ordinary-exact.json")
    pairs=read(ULTRA/"rank-three-angular-rule.json")["hard_pairs"]
    old=read(ULTRA/"five-three-pencil-price.json")
    prev=read(ULTRA/"five-three-merger-species.json")
    tags=singleton_maps(centers,pairs)
    idx={tuple(z["color_pair"]):i for i,z in enumerate(centers)}
    chains=[pencil(z) for z in centers]
    curves={k:parent_map(t) for k,t in tags.items()}
    get=tariffs();all0=Counter();singleton=Counter();strict=Counter();costjet=Counter();where=Counter();reserve=Counter();nc=Counter()
    def flat(q):return tuple(i for i,n in enumerate(q) for _ in range(n))
    for ordinal,(u,c) in enumerate(rule["support"]):
        if ordinal%8==0:check_stop()
        ic=idx[tuple(u)];ch=chains[ic];row=table(c)
        for x in choices(row,4):
            rest=tuple(i-j for i,j in zip(row,x));fx=flat(x);a=len(fx);px=ch(collapse(x))
            for y in choices(rest,2):
                fy=flat(y);b=len(fy);prof=plus(px,ch(collapse(y)))
                d=sum(prof.values());old_nodes=1+d if all(k==1 for k in prof.values()) else 20+d
                m=tuple(sorted((i-j for i,j in zip(rest,y) if i>j),reverse=True))
                # Truncated order-k jets at separate real poles, with classical
                # triangular per-operation charge as a separate sensitivity.
                jet_nodes=min(old_nodes,1+sum(k*(k+1)//2 for k in prof.values()))
                nc[a+b,old_nodes,jet_nodes]+=4
                for s,t,fee,elidable in get(a,b,m):
                    all0[a+b]+=4*old_nodes*fee
                    for j in range(2):
                        for ax in range(2):
                            sh=curves[ic,j,ax,0](fx);wk=curves[ic,j,ax,1](fy)
                            if a+b!=1 or (sh&s and wk&t):singleton[a+b]+=old_nodes*fee
                            if sh&s and wk&t:
                                strict[a+b]+=old_nodes*fee
                                costjet[a+b]+=jet_nodes*fee
                            elif a+b>1:
                                where[a,b,s,t]+=old_nodes*elidable
                                reserve[a+b]+=old_nodes*(fee-elidable)
    assert all(abs(all0[int(k)]-v)<max(.5,1e-11*v) for k,v in old["upper_graph_seconds_by_mergers"].items())
    print("historical replay deltas by block",[(k,all0[int(k)]-v) for k,v in old["upper_graph_seconds_by_mergers"].items()],"post-screen",sum(singleton.values())-prev["upper_seconds"],"one",singleton[1]-prev["remaining_single_merger_seconds"],flush=True)
    baseline_delta=sum(singleton.values())-prev["upper_seconds"]
    assert abs(baseline_delta)<1e-12*prev["upper_seconds"]
    assert abs(singleton[1]-prev["remaining_single_merger_seconds"])<1e-12*singleton[1]
    old_upper=prev["upper_seconds"];new=old_upper-sum(where.values());jet=old_upper-(sum(singleton.values())-sum(costjet.values()))
    assert abs(new-sum(strict.values())-sum(reserve.values()))<1e-12*old_upper
    out=dict(previous=old_upper,revised=new,saving=old_upper-new,
             replay_roundoff_s=baseline_delta, original_by_merger_count=all0,old_species_by_merger_count=singleton,new_by_merger_count=strict,
             common_reservation_retained=sum(reserve.values()), total_before_common_reservation=sum(strict.values()),
             saved_by_branch_species={str(k):v for k,v in where.items()},
             jet_sensitivity=jet,jet_by_mergers=costjet,node_pairs={str(k):v for k,v in nc.items()},
             cpu_s=time.process_time()-tic,elapsed_s=time.perf_counter()-st)
    (COST/"joint-upper-currents.json").write_text(json.dumps(out,indent=2)+"\n",encoding="ascii")
    print("old, new, saved, tentative jets",old_upper,new,old_upper-new,jet,out["cpu_s"],flush=True)
if __name__=="__main__":main()
