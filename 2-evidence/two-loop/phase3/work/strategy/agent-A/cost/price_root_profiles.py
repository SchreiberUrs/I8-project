"""Uniform separate-symbol tariff on every stationary tree partition, one normal axis.

The A22 tree species and doubled charge rules are applied without a numerical
site or transverse polarization. Bare symbols carry explicit composite-root flags.
A22's signed graph-orbit counter and machine tariffs are historical inputs.
"""
from collections import Counter
from functools import cache
from itertools import product
from pathlib import Path
from time import perf_counter,process_time
import json,os,subprocess,sys

COST=Path(__file__).resolve().parent
AGENT=COST.parent
WORKSPACE=AGENT.parents[2]
A=WORKSPACE/"loop"/"two-loop-A"/"work"
ULTRA=WORKSPACE/"work"/"theorist-ultra"
CACHE=COST/"root-signature-counts.jsonl"

def check_stop():
    if (AGENT/"STOP").exists() or (AGENT.parent/"STOP").exists():
        raise SystemExit("STOP")

def read(p):
    return json.loads(p.read_bytes())

def cjs(h,c,s):
    return ((c+s==0 and h>=3) or (c==2 and s==0 and h>=1)
            or (c==3 and h+s==0) or (c==0 and s==2 and h>=1)
            or (c==1 and s==2) or (c==0 and s==4))

@cache
def partitions(mask):
    if mask==0:return ((),)
    first=mask&-mask
    rest=mask^first
    sub=rest
    ans=[]
    while True:
        part=first|sub
        for tail in partitions(mask^part):
            ans.append((part,)+tail)
        if not sub:break
        sub=(sub-1)&rest
    return tuple(ans)

@cache
def parents(h,c,s):
    return [f for f in range(3) if cjs(h+int(f==0),c+int(f==1),s+int(f==2))]

def possible_types(charge):
    if charge%2:return (2,) if abs(charge)<=3 else ()
    return tuple(f for f,qmax in ((0,4),(1,2)) if abs(charge)<=qmax)

def encode(f,q,off):
    return 32*f+2*(q+4)+off

def decode(e):
    return e//32,(e%32)//2-4,e%2

def signatures(word,q):
    n=len(word)
    full=(1<<n)-1
    types=[() for _ in range(full+1)]
    weights=[0]*(full+1)
    for m in range(1,full+1):
        bit=m&-m
        i=bit.bit_length()-1
        weights[m]=weights[m^bit]+q[i]
        if m==bit:
            types[m]=(int("HCS".index(word[i])),)
            continue
        if m.bit_count()>n-2:continue
        aim=set(possible_types(weights[m]))
        if not aim:continue
        reached=set()
        for blocks in partitions(m):
            if len(blocks)<2 or any(not types[b] for b in blocks):continue
            for assn in product(*(types[b] for b in blocks)):
                reached.update(parents(assn.count(0),assn.count(1),assn.count(2)))
            if aim<=reached:break
        types[m]=tuple(sorted(aim&reached))
    sig=Counter()
    for blocks in partitions(full):
        if len(blocks)<2 or any(not types[b] for b in blocks):continue
        allowed=[[encode(f,weights[b],int(b&(b-1)!=0)) for f in types[b]] for b in blocks]
        for assn in product(*allowed):
            sig[tuple(sorted(assn))]+=1
    return sig

def lines_for(signs):
    lines=[]
    for i,sig in enumerate(signs):
        legs=list(map(decode,sig))
        word="".join("HCS"[f] for f,q,u in legs)
        off=sum(u<<j for j,(f,q,u) in enumerate(legs))
        qs=",".join(str(q) for f,q,u in legs)
        lines.append(f"{i} {word} ward tight {off} {qs}")
    return lines

@cache
def persisted_counts():
    counts={}
    if CACHE.is_file():
        for line in CACHE.read_text(encoding="ascii").splitlines():
            sig,val=json.loads(line)
            counts[tuple(sig)]=val
    return counts

def orbit_counts(sigs):
    counts=persisted_counts()
    missing=sorted(set(sigs)-counts.keys(),key=lambda s:(len(s),s))
    for lo in range(0,len(missing),128):
        check_stop()
        jobs=missing[lo:lo+128]
        data="\n".join(lines_for(jobs))+"\n"
        r=subprocess.run([str(A/"A0022Flow.exe")],input=data,text=True,capture_output=True,cwd=COST,check=True)
        got=[list(map(int,l.split())) for l in r.stdout.splitlines()]
        assert len(got)==len(jobs)
        with CACHE.open("a",encoding="ascii") as out:
            for i,(sig,row) in enumerate(zip(jobs,got)):
                assert row[0]==i and len(row)==4 and min(row[1:])>=0
                counts[sig]=row[1:]
                out.write(json.dumps([sig,row[1:]],separators=(",",":"))+"\n")
    return counts,len(missing)

@cache
def phase_data():
    pooled=read(A/"A0021-price-pooled.json")
    base=pooled["phases"]
    three={a:x.copy() for a,x in base.items()}
    for row in read(A/"A0022-rank-three-period.json")["rows"]:
        k=str(row["valence"]);fac=base[k]["machine_factor"]
        three[k]["physical"]=fac*(row["numerator_seconds"][0]+row["merge_seconds"])
        three[k]["FP"]=fac*(row["numerator_seconds"][1]+row["merge_seconds"])
    four=read(A/"A0021-rank4-price.json")["paired_rank_four_phases"]
    for k,entry in three.items():
        for t in ("physical","FP"):
            entry[t]=min(entry[t],four[k][t])
    five=read(A/"A0021-complete-price.json")["rank_five_phases"]
    grouped=read(A/"A0012-grouped-price.json")["grouped_rate"]
    return pooled["units"],[three,four,five,base,base],grouped

@cache
def hist(sig):
    fields=[e//32 for e in sig]
    return ",".join(str(fields.count(i)) for i in range(3))

def check_trees(word,q,sigs):
    code=",".join(str(444+x) for x in q)
    # (q,0,0) in the archive's base-ten shift encoding.
    hard=",".join(str(440+x+4) for x in q[:4])
    data=f"{word} 1 {code} {hard}\n"
    r=subprocess.run([str(A/"A0022FermionTrees.exe")],input=data,text=True,capture_output=True,cwd=COST,check=True)
    truth={}
    for pair in r.stdout.split():
        k,z=map(int,pair.split("="));truth[f"{k//100},{k//10%10},{k%10}"]=z
    got=Counter()
    for sig,n in sigs.items():got[hist(sig)]+=n
    assert truth==dict(got),(truth,got)
    return got

@cache
def lookup_full_profiles():
    rows=read(ULTRA/"simplex-global-profile-price-02468.json")["rows"]
    return {(r[1],tuple(r[2])):r for r in rows}

def price(word,q,receipt=None):
    check_stop()
    start=perf_counter()
    sigs=signatures(word,q)
    placements=check_trees(word,q,sigs)
    counts,new=orbit_counts(sigs)
    k=",".join(str(word.count(s)) for s in "HCS")
    row=lookup_full_profiles()[k,tuple(q)]
    outer=next(s for s in sigs if len(s)==len(q))
    assert counts[outer]==row[4],(counts[outer],row)
    units,phases,grouped=phase_data()
    out=[]
    for r,ph in enumerate(phases,3):
        def unit(h,o):
            n=sum(map(int,h.split(",")));v=str(max(4,n+n%2))
            return o[0]*ph[v]["physical"]+o[1]*ph[v]["FP"]+o[2]*grouped[v]
        fees={}
        stages=Counter()
        for s,num in sigs.items():
            h=hist(s)
            if h not in fees:
                fallback=units[h]
                fees[h]=min(fallback["seconds"],unit(h,fallback["orbits"]))
            stages[len(s)]+=num*min(fees[h],unit(h,counts[s]))
        sep=sum(stages.values())
        compiled=unit(k,row[5])
        old=row[3][r-3]
        out.append(dict(rank=r,old=old,all_partition_separate=sep,compiled=compiled,
                        selected=min(old,sep,compiled),stages=stages))
    result=dict(word=word,q=q,signatures=len(sigs),placements=sum(sigs.values()),new_count_queries=new,
                elapsed_s=perf_counter()-start,summary=out)
    if receipt:
        dst=COST/receipt
        dst.write_text(json.dumps(result,indent=2)+"\n",encoding="ascii")
    return result

if __name__=="__main__":
    result=price(sys.argv[1],tuple(map(int,sys.argv[2].split(","))),sys.argv[3] if len(sys.argv)>3 else None)
    print("queries",result["new_count_queries"],"placements",result["placements"],"elapsed_s",round(result["elapsed_s"],3))
    for x in result["summary"]:
        print(x["rank"],int(x["old"]),int(x["all_partition_separate"]),int(x["selected"]),round(x["old"]/x["selected"],5))
