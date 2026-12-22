"""Search source-visible ray-incidence subfamilies by conditioning the physical edge patterns."""
from collections import Counter,defaultdict
from itertools import combinations
from time import process_time
import argparse,json
from ray_incidence_screen import dictionary,grid,reduce,describe
from single_site_selection import inttable
from single_site_tensor import COST,check_stop,read,np,PAT
from flint import nmod_mat
from bench_b21_join import single_core
def masks(dst):
    src=(0,1,2,3,4,4);edges=[tuple(sorted((u,v))) for u,v in zip(src,dst)]
    d=describe(dst);out={('slot',i,t) for i,t in enumerate(dst)}
    for i,j in combinations(range(6),2):
        for name,cond in [('same target',dst[i]==dst[j]),('same blade',edges[i]==edges[j]),
             ('mutual',src[i]==dst[j] and src[j]==dst[i]),('disjoint',len(set(edges[i]+edges[j]))==4)]:
            if cond:out.add((name,i,j))
    for w in range(5):
        weight=sum(n*(int(w==a)+int(w==b)) for n,(a,b) in zip(PAT,edges))
        out.add(('ray degree',w,weight));out.add(('ray incoming',w,sum(n for n,j in zip(PAT,dst) if j==w)))
    for a,b in combinations(range(5),2):
        val=sum(n for n,e in zip(PAT,edges) if e==(a,b));out.add(('edge multiplicity',a,b,val))
        cross=sum(n for n,e in zip(PAT,edges) if len(set(e)&{a,b})==1);out.add(('cut',a,b,cross))
    for k,v in d.items():out.add((k,v))
    return out
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--prime',type=int,default=1009);ap.add_argument('--cap',type=int,default=65);ap.add_argument('--seed',type=int,default=0);ap.add_argument('--start-key');ap.add_argument('--index',type=int,default=0);z=ap.parse_args()
    st=process_time();check_stop();single_core();p=z.prime
    with np.load(COST/'single-site-exact-tensor.npz') as f:base=inttable(f['tensor']);V=inttable(f['aux'])
    ids,fs=dictionary();a=grid(np.asarray(base%p,np.int64),fs,p);A,aux=reduce(a,np.asarray(V%p,np.int64),p)
    pri=read(COST/f'ray-incidence-screen-{p}.json');labels=defaultdict(set)
    for i,dst in enumerate(ids):
        if np.any(A[i]):
            for key in masks(dst):labels[str(key)].add(i)
    features=sorted(labels.items(),key=lambda k:k[0]);n=0;cache={};seen=set();best=[]
    from random import Random
    rng=Random(18312+z.seed);rng.shuffle(features)
    def test(S):
        nonlocal n
        k=tuple(sorted(S))
        if len(k)<2:return None
        if k not in cache:
            x=A[list(k)];n+=1
            if not np.any(x[:,-1]):cache[k]=None
            else:
                r=nmod_mat(x.tolist(),p).rank();v=nmod_mat(x[:,:-1].tolist(),p).rank();cache[k]=r if r>v else None
        return cache[k]
    if z.start_key:
        assert z.start_key.replace('-','').isalnum();seed=read(COST/(z.start_key+'.json'))['best'][z.index];steps=seed['history']
    else:
        seed=pri['supporting'][z.seed%len(pri['supporting'])];steps=[seed['label']]
    gain=[(seed['rank'],frozenset(seed['ids']),steps)]
    for depth in range(6):
        children=[];stop=False
        for rr,S,steps in gain:
            candidates={}
            for name,t in features:
                a=S&t;b=S-t
                for sc,tag in ((a,name),(b,'except '+name)):
                    if len(sc)>=min(55,len(S)//3) and len(sc)<len(S) and sc not in seen:candidates.setdefault(sc,tag)
            order=list(candidates.items())
            # First explore thinner coherent subsets. A small number of random ties changes the available continuation.
            rng.shuffle(order);order.sort(key=lambda kv:abs(len(kv[0])-int(1.03*rr)))
            for sc,tag in order:
                if n%24==0:
                    check_stop()
                    if process_time()-st>z.cap:stop=True;break
                seen.add(sc);r=test(sc)
                if r is not None:
                    row=(r,sc,steps+[tag]);children.append(row);best.append(row)
        if children:
            children.sort(key=lambda v:(v[0],len(v[1])))
            gain=children[:3]
            print('depth',depth+1,'best',[(r,len(sc)) for r,sc,h in gain],'queries',n,'CPU',round(process_time()-st,1),flush=True)
        if stop or not children:break
    best.sort(key=lambda v:(v[0],len(v[1])));out=dict(prime=p,seed=z.seed,parent=z.start_key,queries=n,cpu_s=process_time()-st,
        best=[dict(rank=r,ids=sorted(sc),history=h) for r,sc,h in best[:16]])
    check_stop();(COST/f'ray-sparse-{p}-{z.seed}.json').write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
    print('best',[(r,len(sc),h) for r,sc,h in best[:2]],'queries',n,'CPU',round(out['cpu_s'],2),flush=True)
if __name__=='__main__':main()
