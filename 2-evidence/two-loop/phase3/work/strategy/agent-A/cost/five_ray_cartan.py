"""Test the minuscule label shapes using pair symmetry and exact exterior label raising."""
from collections import defaultdict
from functools import cache
from itertools import combinations,permutations,product
from time import process_time
import argparse,json
from joint_signed_ward import np,physical_blocks,leg_masks,read,COST,check_stop
from ward_physical_fock import spatial_weight
from flint import nmod_mat

@cache
def columns(d,name,p):
    B=next(q for n,f,q in physical_blocks(d,p)[0] if n==name)
    ms=leg_masks(d)
    out=[]
    for v in B.T:
        terms=[(ms[i],int(v[i])) for i in np.flatnonzero(v)]
        weights={spatial_weight(x) for x,c in terms}
        assert len(weights)==1
        out.append((next(iter(weights)),terms))
    return out

@cache
def transfer(x,y):
    out=[]
    for j in range(8):
        if (x>>j)&1 or not (y>>j)&1:continue
        sign=(-1)**(((x&((1<<j)-1)).bit_count()+(y&((1<<j)-1)).bit_count())%2)
        out.append(((x^(1<<j))|(y^(1<<j))<<8,sign))
    return out

@cache
def injective(a,b,labels,p):
    assert a>=b
    blocks=defaultdict(list)
    for s,t in labels:
        X=columns(a,s,p);Y=columns(b,t,p)
        for k,(u,A) in enumerate(X):
            for l,(v,B) in enumerate(Y):
                if a==b and s==t and k>l:continue
                w=tuple(i+j for i,j in zip(u,v))
                if not w[0]>=w[1]>=w[2]>=0:continue
                blocks[w].append((A,B))
    # The whole kernel is Spin(7)-stable. Every nonzero characteristic-zero summand
    # has a dominant weight, so modular injection on all dominant weights suffices.
    for w,seq in sorted(blocks.items(),key=lambda q:len(q[1])):
        out=[];support=set()
        for A,B in seq:
            col=defaultdict(int)
            for x,c in A:
                for y,d in B:
                    for xy,sg in transfer(x,y):col[xy]+=c*d*sg
                    if a==b:
                        for xy,sg in transfer(y,x):col[xy]+=c*d*sg
            z={m:v%p for m,v in col.items() if v%p}
            if not z:return False
            support.update(z);out.append(z)
        if len(support)<len(out):return False
        keys=sorted(support)
        if nmod_mat([[v.get(m,0) for m in keys] for v in out],p).rank()!=len(out):return False
    return True

def price_code(z):
    u,v=sorted(z[:2]);x,y=sorted(z[3:])
    return ((16*u+v)*16+z[2])*256+16*x+y

def solve(raw,w,r):
    labels=[tuple(a) for a in raw['irrep_labels']]
    by=defaultdict(list)
    for i,(d,n) in enumerate(labels):by[d].append(i)
    row=next(q for q in raw['rows'] if q['r']==r)
    rate={int(k):v for k,v in row['irreducible_prices'].items()}
    K=20-2*w;lo,hi=divmod(K,5);sh=(lo+1,)*hi+(lo,)*(5-hi)
    result=[];allp=list(permutations(range(5)))
    for deg in sorted(set(permutations(sh))):
        check_stop()
        # Order within the two full pairs, or within the two empty pairs, changes no prices.
        if deg[0]>deg[1] or deg[3]>deg[4]:continue
        tuples=list(product(*(by[a] for a in deg)))
        perms=[p for p in allp if tuple(deg[i] for i in p)==deg]
        fees={t:min(rate[price_code(tuple(t[j] for j in p))] for p in perms) for t in tuples}
        direct=max(rate[price_code(t)] for t in tuples);symmetric=max(fees.values())
        def closes(limit):
            miss={t for t in tuples if fees[t]>limit}
            orig=len(miss);seq=[]
            while miss:
                remove=set()
                for i,j in combinations(range(5),2):
                    if deg[i]<deg[j]:i,j=j,i
                    a,b=deg[i],deg[j];contexts=defaultdict(dict)
                    for t in miss:
                        env=t[:min(i,j)]+t[min(i,j)+1:max(i,j)]+t[max(i,j)+1:]
                        pair=(labels[t[i]][1],labels[t[j]][1])
                        if a==b:pair=tuple(sorted(pair))
                        contexts[env].setdefault(pair,[]).append(t)
                    for ev,parts in contexts.items():
                        names=tuple(sorted(parts))
                        if injective(a,b,names,65521) and injective(a,b,names,65519):
                            for hits in parts.values():remove.update(hits)
                if not remove:break
                expanded={tuple(t[j] for j in p) for p in perms for t in remove}
                assert expanded<=miss
                miss-=expanded;seq.append(len(expanded))
            return not miss,[orig,seq,len(miss)]
        grid=sorted(set(fees.values()));L=-1;R=len(grid)-1
        while R-L>1:
            mid=(L+R)//2
            if closes(grid[mid])[0]:R=mid
            else:L=mid
        ok,h=closes(grid[R]);assert ok
        bad=None if R==0 else closes(grid[R-1])[1]
        result.append(dict(deg=deg,direct=direct,symmetric=symmetric,cartan=grid[R],rounds=h,previous=bad))
    return dict(w=w,r=r,shape=sh,direct=max(z['direct'] for z in result),symmetric=max(z['symmetric'] for z in result),
                cartan=max(z['cartan'] for z in result),orientations=result)

def main():
    z=argparse.ArgumentParser();z.add_argument('weights',nargs='+',type=int);z.add_argument('--profile',default='joint');z.add_argument('--ranks',nargs='+',type=int,default=[3,4,5,6]);z=z.parse_args()
    st=process_time()
    for w in z.weights:
        raw=read(COST/f'five-ray-pair-prices-{z.profile}-w{w}.json')
        rows=[]
        for r in z.ranks:
            check_stop();x=solve(raw,w,r);rows.append(x)
            print(w,r,*(round(x[k]) for k in ('direct','symmetric','cartan')),'cpu',round(process_time()-st,2),flush=True)
        check_stop();(COST/f'five-ray-cartan-{z.profile}-w{w}.json').write_text(json.dumps(dict(rows=rows,cpu_s=process_time()-st),separators=(',',':'))+'\n','ascii')
if __name__=='__main__':main()
