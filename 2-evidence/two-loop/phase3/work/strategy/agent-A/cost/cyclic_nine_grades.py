"""Certify nine-slot occupation menus at a conserving cyclic three-dimensional witness.

An allowed histogram includes every permutation of the nine holes-degrees and
every polarization at these grades. Its price is the largest eligible physical
species/normal-charge tariff. Crossing, rotation or quantum supersymmetry is
never used to identify two quantum readings. Only the classical rank witness
uses cyclic symmetry.
"""
from collections import Counter,defaultdict
from functools import cache
from hashlib import sha256
from itertools import combinations,combinations_with_replacement,product
from math import factorial,prod
import argparse,json,random,sys,time
from price_root_profiles import A,ULTRA,COST,check_stop,read
sys.path[:0]=[str(A),str(ULTRA)]
import physical_gravitino_cut
import numpy as np
from flint import nmod_mat
from ward_three_gravitons import dimension
from refine_portfolio import BothMenus

@cache
def bits(mask):
    return tuple(i for i in range(9) if mask>>i&1)

def nine_character(shape,freq):
    # Branch the Schur character by horizontal strips, reducing monomials modulo t^9-1.
    @cache
    def visit(sh,j):
        if not j:return (1,)+(0,)*8 if not sh else (0,)*9
        if len(sh)>j:return (0,)*9
        z=[0]*9
        for mu in product(*(range(b,a+1) for a,b in zip(sh,sh[1:]+(0,)))) if sh else [()]:
            k=(sum(sh)-sum(mu))*freq[j-1]%9
            for a,x in enumerate(visit(tuple(b for b in mu if b),j-1)):z[(a+k)%9]+=x
        return tuple(z)
    return visit(tuple(x for x in shape if x),len(freq))

def table(p,n,rng):
    omega=next(k for k in (pow(a,(p-1)//9,p) for a in range(2,p)) if pow(k,9,p)==1 and pow(k,3,p)!=1)
    # The two momentum spinors have Fourier exponents 1,2. Their mandatory
    # factor in eight flavours adds 8*(1+2) to all characters.
    seq=np.array([[pow(omega,j*k,p) for j in range(9)] for k in range(9)],np.int64)
    L=seq[[1,2]]
    freq=(0,3,4,5,6)
    assert not np.any(L@L.T%p) and not np.any(L@seq[list(freq)].T%p)
    co=rng.integers(0,p,(n,5,5),dtype=np.int64)
    flags=(co@seq[list(freq)])%p
    T=np.zeros((512,n),np.int64)
    for j,k in combinations(range(9),2):
        T[(1<<j)|(1<<k)]=(L[0,j]*L[1,k]-L[0,k]*L[1,j])%p
    for h in range(1,6):
        for J in combinations(range(9),h+2):
            m=sum(1<<j for j in J)
            for t,j in enumerate(reversed(J)):
                T[m]+=((-1)**t)*(flags[:,h-1,j]*T[m^(1<<j)]%p)
            T[m]%=p
    for h in range(6):
        for _ in range(3):
            ix=int(rng.integers(n));J=tuple(sorted(map(int,rng.choice(9,h+2,replace=False))))
            M=np.vstack((L,flags[ix,:h]))[:,J]
            assert T[sum(1<<j for j in J),ix]==int(nmod_mat(M.tolist(),p).det())
    orbit=np.zeros((512,9,n),np.int64)
    for m in range(512):
        for g in range(9):
            perm=[(i+g)%9 for i in bits(m)]
            sg=(-1)**sum(u>v for j,u in enumerate(perm) for v in perm[j+1:])
            orbit[m,g]=sg*T[sum(1<<i for i in perm)]%p
    return omega,freq,orbit

def seed_table(degrees,counts):
    cols=list(counts);s=[]
    for size in degrees:
        chosen=sorted(range(9),key=lambda j:-cols[j])[:size]
        if min(cols[i] for i in chosen)<=0:return None
        for i in chosen:cols[i]-=1
        s.append(sum(1<<i for i in chosen))
    return tuple(s) if not any(cols) else None

def draw(proto,rng):
    sets=list(proto)
    for _ in range(26):
        i,j=rng.sample(range(8),2);a=sets[i]&~sets[j];b=sets[j]&~sets[i]
        if a and b:
            t=1<<rng.choice(bits(a))|1<<rng.choice(bits(b));sets[i]^=t;sets[j]^=t
    perm=rng.sample(range(9),9)
    return tuple(sum(1<<perm[j] for j in bits(m)) for m in sets)

def test(sh,hs,p,seed,mix,extra):
    freq=(0,3,4,5,6)
    dm=nine_character(sh,freq);d=dimension(sh)
    assert sum(dm)==d
    n=min(d,max(dm)+extra);nb=n+extra
    if 8*(512*9*n+9*n*nb)>500_000_000:raise MemoryError("above the per-shape memory allowance")
    rng=np.random.default_rng(seed+int("".join(map(str,sh)))+d)
    rng2=random.Random(int(rng.integers(1000000000)))
    om,_,T=table(p,n,rng)
    degrees=[2+sum(v>c for v in sh) for c in range(8)]
    pool=[];weights=[]
    for h in hs:
        x=seed_table(degrees,h)
        if x is not None:
            pool.append(x);weights.append(min(2500,factorial(9)//prod(factorial(v) for v in Counter(h).values()))**0.4)
    if not pool:return dict(dimension=d,rank=0,reason="zero targets")
    Y=np.zeros((9,nb,n),np.int64)
    for k,x in enumerate(rng2.choices(pool,weights,k=mix*nb)):
        if k%32==0:check_stop()
        sets=draw(x,rng2)
        v=int(rng.integers(1,p))
        for m in sets:v=v*T[m]%p
        Y[:,k//mix]+=v
    Y%=p
    ranks=[]
    for char in range(9):
        z=sum(pow(om,(-char*g)%9,p)*Y[g] for g in range(9))%p
        ranks.append(int(nmod_mat(z.tolist(),p).rank()))
    assert sum(ranks)<=d and all(x<=y for x,y in zip(sorted(ranks),sorted(dm))), (sh,dm,ranks)
    return dict(dimension=d,rank=sum(ranks),character_ranks=ranks,full_character_dimensions=dm,n=n,mixture=mix,extra=extra,seed=seed)

def run(args):
    m=BothMenus();vals,known=m.history();vals=m.conservative(vals,known)
    search=defaultdict(list)
    for i,(word,q) in enumerate(zip(m.word,m.q)):
        if sum(q)==-2*args.w:
            search[tuple(sorted(4+t for t in q))].append(i)
    cap=m.family[args.w,args.r][0]*args.fraction
    fees={h:max(vals[i][args.r-3] for i in ids) for h,ids in search.items()}
    hs=sorted(h for h,v in fees.items() if v<=cap)
    assert hs
    price=max(fees[h] for h in hs)
    fingerprint=sha256(json.dumps(hs).encode()).hexdigest()[:12]
    dst=COST/f"cyclic-w{args.w}-r{args.r}-{fingerprint}-p{args.p}.json"
    out=read(dst) if dst.exists() else dict(w=args.w,r=args.r,p=args.p,menu=hs,price=price,profiles=len(known),results={})
    assert out["menu"]==[list(h) for h in hs] or out["menu"]==hs
    shapes=sorted((tuple(reversed(x)) for x in combinations_with_replacement(range(9),5) if sum(x)==20-2*args.w),key=dimension)
    start=time.monotonic();cpu=time.process_time()
    print("Menu",len(hs),"histograms of",len(search),"rate",price,"shapes",len(shapes),"maximum",dimension(shapes[-1]),flush=True)
    for sh in shapes:
        dim=dimension(sh);k=",".join(map(str,sh))
        if time.monotonic()-start>=args.seconds:break
        if dim>args.maxdim or (args.only and k!=args.only):continue
        if out["results"].get(k,{}).get("rank")==dim:continue
        st=time.monotonic()
        z=test(sh,hs,args.p,args.seed,args.mix,args.extra)
        if z["rank"]>=out["results"].get(k,{}).get("rank",0):out["results"][k]=z
        out["complete"]=len(out["results"])==len(shapes) and all(i["rank"]==i["dimension"] for i in out["results"].values())
        out["price"]=min(price,out["price"]);out["last_process_cpu_s"]=time.process_time()-cpu
        dst.write_text(json.dumps(out,indent=2)+"\n","ascii")
        print(k,z["rank"],dim,round(time.monotonic()-st,2),flush=True)
        if z["rank"]<dim and args.failfast:break
if __name__=="__main__":
    c=argparse.ArgumentParser()
    c.add_argument("w",type=int);c.add_argument("r",type=int);c.add_argument("fraction",type=float)
    c.add_argument("--p",type=int,default=65521);c.add_argument("--seed",type=int,default=42017)
    c.add_argument("--mix",type=int,default=10);c.add_argument("--extra",type=int,default=8)
    c.add_argument("--maxdim",type=int,default=4000);c.add_argument("--seconds",type=float,default=220)
    c.add_argument("--only",default="");c.add_argument("--failfast",action="store_true")
    run(c.parse_args())
