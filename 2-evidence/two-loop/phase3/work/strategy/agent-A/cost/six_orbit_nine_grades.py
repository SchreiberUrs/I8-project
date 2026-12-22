"""Test whole nine-slot degree menus on the S6 Ward simplex, with only attainable hard-bit assignments.

For each flavour exactly one or two of the three distinguished hard slots must be occupied.
Their nonzero six scalar pivots reduce its nine-coordinate minor to the corresponding
seven-slot minor. The sampled rows retain the hard occupancy needed to belong to a
purchased nine-slot grade. No independent hard-irrep coverage at each effective grade is assumed.
"""
from collections import Counter
from functools import cache
from itertools import combinations,combinations_with_replacement
import argparse,json,random,time
from cyclic_nine_grades import (A,ULTRA,COST,BothMenus,sha256,dimension,check_stop,read,
                               np,nmod_mat,prod,factorial)
from ward_three_graviton_orbits import tables,PERMS,transforms,multiplicities

@cache
def seed(degrees,cols):
    c=list(cols);out=[]
    for d in degrees:
        if d<0 or d>len(c):return None
        chosen=sorted(range(len(c)),key=lambda j:-c[j])[:d]
        if any(c[j]<=0 for j in chosen):return None
        for j in chosen:c[j]-=1
        out.append(sum(1<<j for j in chosen))
    return tuple(out) if not any(c) else None

def prototypes(sh,hs):
    degrees=tuple(2+sum(a>i for a in sh) for i in range(8))
    seen={}
    hards=set()
    for h in hs:
        for cols in set(combinations(h,3)):
            k=sum(cols)-8
            if not 0<=k<=8:continue
            six=list(h)
            for v in cols:six.remove(v)
            soft=tuple(six); hards.add((soft,cols))
    for soft,hard in sorted(hards):
        k=sum(hard)-8
        for slots in combinations(range(8),k):
            s0=set(slots);twice=tuple(1+int(i in s0) for i in range(8))
            hmat=seed(twice,hard)
            if hmat is None:continue
            spart=tuple(v-t for v,t in zip(degrees,twice))
            smat=seed(spart,soft)
            if smat is None:continue
            flag=sum(1<<i for i in s0)
            seen[soft,flag]=smat,flag,hmat
    return list(seen.values())

@cache
def bits6(m):return tuple(i for i in range(6) if m>>i&1)

def draw(x,rng):
    soft,mask,hard=x;z=list(soft)
    for _ in range(28):
        i,j=rng.sample(range(8),2);a=z[i]&~z[j];b=z[j]&~z[i]
        if a and b:
            flip=1<<rng.choice(bits6(a))|1<<rng.choice(bits6(b))
            z[i]^=flip;z[j]^=flip
    perm=rng.sample(range(6),6)
    return tuple(sum(1<<perm[j] for j in bits6(s)) | (64 if mask>>i&1 else 0) for i,s in enumerate(z))

def test(sh,hs,p,seedoff,mix,extra):
    pool=prototypes(sh,hs);d=dimension(sh)
    if not pool:return dict(rank=0,dimension=d,reason="no compatible hard and soft margins")
    reps=transforms(p);mult=multiplicities(sh,p)
    n=min(d,max((v+reps[t].shape[1]-1)//reps[t].shape[1] for t,v in mult.items())+extra)
    nb=n+extra;st=time.perf_counter()
    rng=np.random.default_rng(56983+d+seedoff);rng2=random.Random(3491+d+seedoff)
    T=tables(p,n,rng);Y=np.zeros((720,nb,n),np.int64)
    for j in range(nb):
        if j%4==0:check_stop()
        for x in rng2.choices(pool,k=mix):
            masks=draw(x,rng2)
            a=int(rng.integers(1,p))
            for m in masks:a=a*T[m]%p
            Y[:,j]+=a
    Y%=p
    coeff=Y.reshape(720,-1).astype(np.float64)
    assert 720*(p-1)**2<2**53
    blocks={}
    for t,m in mult.items():
        if not m:continue
        check_stop()
        rep=reps[t];f=rep.shape[1]
        dual=rep.transpose(1,2,0).reshape(f*f,720).astype(np.float64)
        out=np.rint(dual@coeff).astype(np.int64)%p
        matrix=out.reshape(f,f,nb,n).transpose(2,0,3,1).reshape(nb*f,n*f)
        rank=int(nmod_mat(matrix.tolist(),p).rank());assert rank<=m
        blocks[str(t)]=[f,m,rank]
    return dict(dimension=d,rank=sum(f*r for f,m,r in blocks.values()),blocks=blocks,
                available_prototypes=len(pool),seed=seedoff,mix=mix,extra=extra,elapsed_s=time.perf_counter()-st)

def run(a):
    from collections import defaultdict
    m=BothMenus();vals,known=m.history();vals=m.conservative(vals,known)
    group=defaultdict(list)
    for i,q in enumerate(m.q):
        if sum(q)==-2*a.w:group[tuple(sorted(4+t for t in q))].append(i)
    fees={h:max(vals[i][a.r-3] for i in ids) for h,ids in group.items()}
    bound=m.family[a.w,a.r][0]*a.fraction
    hs=sorted(h for h,v in fees.items() if v<=bound)
    price=max(fees[h] for h in hs)
    sig=sha256(json.dumps(hs).encode()).hexdigest()[:12]
    dst=COST/f"six-orbit-nine-w{a.w}-r{a.r}-{sig}-p{a.p}.json"
    out=read(dst) if dst.exists() else dict(w=a.w,r=a.r,p=a.p,menu=hs,price=price,profiles=len(known),results={})
    shapes=sorted((tuple(reversed(x)) for x in combinations_with_replacement(range(9),5) if sum(x)==20-2*a.w),key=dimension,reverse=a.desc)
    start=time.perf_counter();c0=time.process_time()
    print("Whole nine-grade menu",len(hs),"tariff",price,"largest component",max(map(dimension,shapes)),flush=True)
    for sh in shapes:
        check_stop()
        if time.perf_counter()-start>=a.seconds:break
        d=dimension(sh);k=",".join(map(str,sh))
        if d>a.maxdim or d<a.mindim or out["results"].get(k,{}).get("rank")==d:continue
        before=time.perf_counter();z=test(sh,hs,a.p,a.seed,a.mix,a.extra)
        if z["rank"]>=out["results"].get(k,{}).get("rank",0):out["results"][k]=z
        out["complete"]=len(out["results"])==len(shapes) and all(x["rank"]==x["dimension"] for x in out["results"].values())
        out["last_cpu_s"]=time.process_time()-c0;out["price"]=min(out["price"],price)
        dst.write_text(json.dumps(out,indent=2)+"\n","ascii")
        print(k,z["rank"],d,round(time.perf_counter()-before,2),flush=True)
        if a.failfast and z["rank"]!=d:break
if __name__=="__main__":
    c=argparse.ArgumentParser();c.add_argument("w",type=int);c.add_argument("r",type=int);c.add_argument("fraction",type=float)
    c.add_argument("--p",type=int,default=65521);c.add_argument("--seed",type=int,default=0);c.add_argument("--extra",type=int,default=5)
    c.add_argument("--mix",type=int,default=8);c.add_argument("--seconds",type=float,default=180)
    c.add_argument("--maxdim",type=int,default=50000);c.add_argument("--mindim",type=int,default=0)
    c.add_argument("--desc",action="store_true");c.add_argument("--failfast",action="store_true");run(c.parse_args())
