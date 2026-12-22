"""Exact Spin(10) dimensions of dressed one-primary-ghost stationary probes at weight 20.

This is an integer constant-term calculation. The Weyl quadrature is an identity in integral
cyclic characters, with certified carry-free Kronecker packing. It uses no finite-field ranks.
"""
import argparse
import json
import sys
from itertools import combinations
from math import comb, prod
from pathlib import Path
from time import process_time
from functools import lru_cache

ROOT=Path(__file__).resolve().parent
N=53
CAP=42
MAXN=11
# Optional exact GMP integer backend already used by the project. The standard-library
# integer implementation is sufficient for a clean offline replay.
if "--python-int" not in sys.argv:
    local=ROOT.parents[2]/"work"/"order2-explicit"/"runtime-local"
    if local.is_dir(): sys.path.insert(0,str(local))
    try:
        from flint import fmpz as PackedInt
    except ImportError:
        PackedInt=int
else:
    PackedInt=int


def majorant():
    # The ordered, unconstrained ordinary slots dominate every coefficient of every cyclic character.
    one=[(231 if k%2==0 else 352)*comb(9+k//2,9) for k in range(CAP+1)]
    z=[1]+[0]*CAP
    mx=1
    for n in range(1,MAXN+1):
        z=[sum(one[k]*z[w-k] for k in range(w+1)) for w in range(CAP+1)]
        mx=max(mx,max(z))
    return mx


BITS=8*((((16*majorant()).bit_length()+7)//8)+1)
WIDTH=N*BITS
TOP=1<<WIDTH
MASK=PackedInt(TOP-1)
DIG=(1<<BITS)-1
ZERO=[0]*N
ONE=[1]+[0]*(N-1)


def fold(v):
    # Evaluation at 2^BITS, then two exact end-around shifts implement x^N=1.
    r=(v & MASK)+(v>>WIDTH)
    r=(r & MASK)+(r>>WIDTH)
    return r-MASK if r>=MASK else r+MASK if r<0 else r


def pack(v):
    return sum(int(x)<<(BITS*i) for i,x in enumerate(v))


def unpack(v):
    v=int(v)
    return [(v>>(i*BITS))&DIG for i in range(N)]


def shift(v,k):
    k%=N
    return v[-k:]+v[:-k] if k else v.copy()


def add(a,b):
    return [x+y for x,y in zip(a,b)]


def mul(a,b):
    # Positive small one-leg characters only. A dimension check below detects packing or carry errors.
    return unpack(fold(pack(a)*pack(b)))


def combine(*terms):
    a=[sum(c*v[j] for c,v in terms) for j in range(N)]
    assert min(a)>=0
    return a


def wedge(symweights, rank):
    v=ZERO.copy()
    for inds in combinations(symweights,rank):
        v[sum(inds)%N]+=1
    return v


def symdegree(weights,cap):
    data=[ONE.copy()]+[ZERO.copy() for _ in range(cap)]
    for x in weights:
        for d in range(1,cap+1):
            data[d]=add(data[d],shift(data[d-1],x))
    return data


def prepare(point):
    T=[y for x in point for y in (x,-x)]
    V=[0]+T
    vc=wedge(V,1)
    formg=wedge(V,2)
    C=wedge(V,3)
    H=combine((1,mul(vc,vc)),(-1,formg))
    S=ONE.copy()
    for x in point:
        y=x*pow(2,-1,N)%N
        S=add(shift(S,y),shift(S,-y))
    RS=mul(vc,S)
    assert [sum(ch) for ch in (vc,formg,C,H,S,RS)]==[11,55,165,66,32,352]
    sym=symdegree(T,CAP//2)
    def d(k):
        return sym[k] if k>=0 else ZERO
    HC=add(H,C)
    G=add(vc,formg)
    B=[]; F=[]
    for k in range(CAP//2+1):
        B.append(combine((1,mul(d(k),HC)),(-1,mul(d(k-2),HC)),(1,mul(d(k-3),G)),
                         (-1,mul(d(k-4),vc)),(1,d(k-5))))
        F.append(combine((1,mul(d(k),RS)),(-1,mul(d(k-1),RS)),(1,mul(d(k-2),S))))
    weyl=ONE.copy()
    for i,x in enumerate(point):
        for y in point[:i]:
            for alpha in (x+y,x-y):
                pos,neg=shift(weyl,alpha),shift(weyl,-alpha)
                weyl=[2*v-a-b for v,a,b in zip(weyl,pos,neg)]
    assert sum(weyl)==0
    # weight[j] is the coefficient of x^-j in Weyl times the primary ghost character.
    def integration_weights(ghost):
        return [sum(ghost[t]*weyl[(-j-t)%N] for t in range(N)) for j in range(N)]
    def control(a,b):
        return sum(x*y for x,y in zip(a,integration_weights(b)))
    controls=[weyl[0],control(vc,vc),control(S,S),control(vc,formg)]
    return B,F,[integration_weights(ch) for ch in (vc,formg,S)],controls


def adams(v,k):
    inverse=pow(k,-1,N)
    return PackedInt(pack([v[(j*inverse)%N] for j in range(N)]))


def single(point, validate=False):
    B,F,weighted,ctrl=prepare(point)
    base=[(F if w%2 else B)[w//2] for w in range(CAP+1)]
    powers=[None]
    for k in range(1,MAXN+1):
        powers.append([(-1 if w%2 and k%2==0 else 1)*adams(base[w],k)
                       for w in range(CAP//k+1)])
    hs=[[1]+[0]*CAP]
    reads=[]
    for n in range(1,MAXN+1):
        row=[0]*(CAP+1)
        for k in range(1,n+1):
            prev=hs[n-k]
            for j,x in enumerate(powers[k]):
                z=k*j
                if k==n:
                    row[z]+=x
                else:
                    for t in range(CAP-z+1):
                        row[z+t]+=x*prev[t]
        row=[fold(v) for v in row]
        assert all(v%n==0 for v in row)
        row=[v//n for v in row]
        hs.append(row)
        ev,odd=unpack(row[42]),unpack(row[41])
        reads.append([sum(u*v for u,v in zip(wt,ch)) for wt,ch in zip(weighted,(ev,ev,odd))])
        if validate:
            ref=raw_stationary()
            assert sum(ev)==ref[n][42] and sum(odd)==ref[n][41]
    return ctrl,reads


@lru_cache(None)
def raw_stationary():
    def h(j): return comb(9+j,9) if j>=0 else 0
    bos=[231*(h(k)-h(k-2))+66*h(k-3)-11*h(k-4)+h(k-5) for k in range(22)]
    ferm=[352*(h(k)-h(k-1))+32*h(k-2) for k in range(22)]
    base=[(ferm if w%2 else bos)[w//2] for w in range(CAP+1)]
    hs=[[1]+[0]*CAP]
    for n in range(1,MAXN+1):
        row=[sum(((-1 if j%2 and k%2==0 else 1)*base[j]*hs[n-k][w-k*j])
                 for k in range(1,n+1) for j in range(w//k+1)) for w in range(CAP+1)]
        assert all(v%n==0 for v in row)
        hs.append([v//n for v in row])
    return hs


@lru_cache(None)
def orbits():
    todo=set(combinations(range((N+1)//2),5))
    ans=[]
    for point in sorted(todo.copy()):
        if point not in todo: continue
        orb={tuple(sorted(min(k*x%N,(-k*x)%N) for x in point)) for k in range(1,(N+1)//2)}
        assert orb<=todo
        todo-=orb
        ans.append((point,len(orb)*(1 if 0 in point else 2)))
    assert not todo
    return ans


def interrupted():
    return any((p/c).exists() for p in (ROOT.parent,ROOT.parents[1]) for c in ('STOP','PAUSE'))


def counts(start,end):
    begin=process_time()
    rs=orbits()
    sums=[[0]*3 for _ in range(MAXN)]
    controls=[0]*4
    for i in range(start,min(end,len(rs))):
        if interrupted(): raise RuntimeError('control file present')
        point,m=rs[i]
        c,z=single(point, validate=((i-start)%64==0))
        controls=[u+m*v for u,v in zip(controls,c)]
        sums=[[u+m*v for u,v in zip(aa,bb)] for aa,bb in zip(sums,z)]
    return {'start':start,'end':min(end,len(rs)),'orbit_count':len(rs),'sums':sums,
            'controls':controls,'exact_packing_bits':BITS,'CPU_seconds':round(process_time()-begin,4)}


def final(parts):
    pos=0
    cap=len(orbits())
    den=(N-1)*N**4
    tot=[[0]*3 for _ in range(MAXN)]
    ctr=[0]*4
    cpu=0
    for z in sorted(parts,key=lambda j:j['start']):
        assert z['start']==pos and z['end']>pos and z['orbit_count']==cap
        pos=z['end'];cpu+=z['CPU_seconds']
        tot=[[u+v for u,v in zip(a,b)] for a,b in zip(tot,z['sums'])]
        ctr=[u+v for u,v in zip(ctr,z['controls'])]
    assert pos==cap and ctr==[den*x for x in (1,2,2,1)]
    assert all(x>=0 and x%den==0 for r in tot for x in r)
    raw=raw_stationary()
    vals=[]
    for n,row in enumerate(tot,1):
        f,g,s=(v//den for v in row)
        vals.append({"ordinary_inputs":n,"diffeomorphism_and_KK":f,"three_form_and_two_form":g,
                     "local_supersymmetry":s,"all_primary":f+g+s,
                     "before_Spin10":66*raw[n][42]+32*raw[n][41]})
    return {'torus_order':N,'Weyl_Galois_orbits':cap,'coordinate_exponent_bound':52,
            'exact_packing_bits':BITS,'independent_control_multiplicities':[u//den for u in ctr],
            'total_CPU_seconds':round(cpu,4),'by_ordinary_valence':vals,
            'primary_lower_through_ten_total_slots':sum(r['all_primary'] for r in vals[:9]),
            'primary_all_through_eleven_total_slots':sum(r['all_primary'] for r in vals[:10]),
            'all_twelve_total_slots_if_undirected':sum(r['all_primary'] for r in vals)}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--start',type=int,default=0)
    parser.add_argument('--end',type=int)
    parser.add_argument('--chunk',type=int,default=16)
    parser.add_argument('--benchmark',action='store_true')
    parser.add_argument('--merge',action='store_true')
    parser.add_argument('--python-int',action='store_true')
    args=parser.parse_args()
    if args.benchmark:
        print(json.dumps(counts(args.start,args.end or args.start+1)),flush=True)
        return
    partdir=ROOT/'B14-spin-checkpoints'
    if args.merge:
        z=final([json.loads(p.read_bytes()) for p in partdir.glob('part-*.json')])
        (ROOT/'B14-primary-spin.json').write_bytes((json.dumps(z,indent=2,sort_keys=True)+'\n').encode())
        print(json.dumps(z,indent=2))
        return
    partdir.mkdir(exist_ok=True)
    end=min(args.end or len(orbits()),len(orbits()))
    for k in range(args.start,end,args.chunk):
        dest=partdir/f'part-{k:05d}.json'
        if dest.exists():
            assert json.loads(dest.read_bytes())['end']==min(k+args.chunk,end)
            continue
        z=counts(k,min(k+args.chunk,end))
        tmp=dest.with_suffix('.tmp')
        tmp.write_bytes((json.dumps(z,sort_keys=True)+'\n').encode())
        tmp.replace(dest)
        print(k,z['end'],z['CPU_seconds'],flush=True)


if __name__=='__main__':
    main()
